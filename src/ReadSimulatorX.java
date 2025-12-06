import org.apache.commons.cli.*;
import org.apache.commons.math3.distribution.NormalDistribution;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.util.*;
import java.util.stream.Collectors;

public class ReadSimulatorX {
    private final Map<String, FaiEntry> fai = new HashMap<>();
    private final Map<String, List<LoadedSpan>> loadedSpans = new HashMap<>();
    private final Map<String, Transcript> idToTr = new HashMap<>();
    private final Map<String, Integer> trToCount = new HashMap<>();
    private RandomAccessFile raf;

    public static void main(String[] argv) throws Exception {
        CommandLine cmd = parseArgs(argv);
        int readLength = Integer.parseInt(cmd.getOptionValue("length"));
        int frMean = Integer.parseInt(cmd.getOptionValue("frlength"));
        int frSD = Integer.parseInt(cmd.getOptionValue("SD"));
        String readcounts = cmd.getOptionValue("readcounts");
        double mutationRate = Double.parseDouble(cmd.getOptionValue("mutationrate"));
        File fasta = new File(cmd.getOptionValue("fasta"));
        File fidx = new File(cmd.getOptionValue("fidx"));
        File gtf = new File(cmd.getOptionValue("gtf"));
        File outdir = new File(cmd.getOptionValue("od"));
        if (!outdir.exists()) outdir.mkdirs();

        ReadSimulatorX sim = new ReadSimulatorX();
        sim.raf = new RandomAccessFile(fasta, "r");

// -------- Input loading --------
        sim.readFai(fidx);
        sim.readReadcounts(readcounts);
        sim.readGtfAndCollectTranscripts(gtf);
        sim.mergeAndLoadSpans();
        sim.buildTranscriptSequences();

// -------- Generate reads --------
        sim.generateReads(readLength, frMean, frSD, mutationRate, outdir);

        sim.raf.close();
        System.out.println("Simulation finished.");

    }
    private static CommandLine parseArgs(String[] argv) {
        Options options = new Options();
        options.addOption(Option.builder().longOpt("length").hasArg().required().build());
        options.addOption(Option.builder().longOpt("frlength").hasArg().required().build());
        options.addOption(Option.builder().longOpt("SD").hasArg().required().build());
        options.addOption(Option.builder().longOpt("readcounts").hasArg().required().build());
        options.addOption(Option.builder().longOpt("mutationrate").hasArg().required().build());
        options.addOption(Option.builder().longOpt("fasta").hasArg().required().build());
        options.addOption(Option.builder().longOpt("fidx").hasArg().required().build());
        options.addOption(Option.builder().longOpt("gtf").hasArg().required().build());
        options.addOption(Option.builder().longOpt("od").hasArg().required().build());
        CommandLineParser parser = new DefaultParser();
        HelpFormatter hf = new HelpFormatter();
        try {
            return parser.parse(options, argv);
        } catch (ParseException e) {
            System.err.println("ERROR: " + e.getMessage());
            hf.printHelp("ReadSimulator", options);
            System.exit(1);
            return null;
        }
    }
    private void readFai(File fidx) throws IOException {
        try (BufferedReader br = new BufferedReader(new FileReader(fidx))) {
            String line;
            while ((line = br.readLine()) != null) {
                String[] c = line.split("\t");
                String name = c[0];
                long len = Long.parseLong(c[1]);
                long off = Long.parseLong(c[2]);
                int lineBases = Integer.parseInt(c[3]);
                int lineBytes = Integer.parseInt(c[4]);
                fai.put(name, new FaiEntry(name, len, off, lineBases, lineBytes));
            }
        }
    }
    private void readReadcounts(String fn) throws IOException {
        try (BufferedReader br = new BufferedReader(new FileReader(fn))) {
            String line;
            br.readLine();
            while ((line = br.readLine()) != null) {
                if (line.trim().isEmpty()) continue;
                String[] c = line.split("[\t, ]+");
                if (c.length < 3) continue;
                String gene = c[0];
                String tr = c[1];
                int cnt = Integer.parseInt(c[2]);
                trToCount.put(tr, cnt);
            }
        }
    }
    private void readGtfAndCollectTranscripts(File gtf) throws IOException {
        try (BufferedReader br = new BufferedReader(new FileReader(gtf))) {
            String line;
            while ((line = br.readLine()) != null) {
                if (line.startsWith("#") || line.trim().isEmpty()) continue;
                String[] c = line.split("\t");
                if (c.length < 9) continue;
                String chr = c[0];
                String type = c[2];
                if (!type.equalsIgnoreCase("exon")) continue;
                long start = Long.parseLong(c[3]);
                long end = Long.parseLong(c[4]);
                String attrs = c[8];
                String transcriptId = parseAttr(attrs, "transcript_id");
                String geneId = parseAttr(attrs, "gene_id");
                String strandS = c[6];
                char strand = strandS.isEmpty() ? '+' : strandS.charAt(0);
                if (transcriptId == null) continue;
                Transcript tr = idToTr.computeIfAbsent(transcriptId, k -> {
                    Transcript t = new Transcript();
                    t.id = transcriptId;
                    t.geneId = geneId;
                    t.chr = chr;
                    t.strand = strand;
                    return t;
                });
                if (!chr.equals(tr.chr)) {
                    continue;
                }
                tr.exons.add(new Exon(chr, start, end));
            }
        }
        idToTr.keySet().removeIf(k -> !trToCount.containsKey(k));
    }
    private static String parseAttr(String attrs, String key) {
        int i = attrs.indexOf(key);
        if (i < 0) return null;
        int q1 = attrs.indexOf('"', i);
        if (q1 < 0) return null;
        int q2 = attrs.indexOf('"', q1 + 1);
        if (q2 < 0) return null;
        return attrs.substring(q1 + 1, q2);
    }
    private void mergeAndLoadSpans() throws IOException {
        Map<String, List<long[]>> spansPerChr = new HashMap<>();
        for (Map.Entry<String, Integer> e : trToCount.entrySet()) {
            Transcript tr = idToTr.get(e.getKey());
            if (tr == null) continue;
            for (Exon ex : tr.exons) {
                spansPerChr.computeIfAbsent(ex.chr, k -> new ArrayList<>()).add(new long[]{ex.start, ex.end});
            }
        }
        for (Map.Entry<String, List<long[]>> me : spansPerChr.entrySet()) {
            String chr = me.getKey();
            List<long[]> spans = me.getValue();
            spans.sort(Comparator.comparingLong(a -> a[0]));
            List<long[]> merged = new ArrayList<>();
            long curS = -1, curE = -1;
            for (long[] p : spans) {
                long s = p[0], e = p[1];
                if (curS == -1) {
                    curS = s;
                    curE = e;
                } else if (s <= curE + 1) {
                    curE = Math.max(curE, e);
                } else {
                    merged.add(new long[]{curS, curE});
                    curS = s;
                    curE = e;
                }
            }
            if (curS != -1) merged.add(new long[]{curS, curE});
            FaiEntry fe = fai.get(chr);
            if (fe == null) continue;
            List<LoadedSpan> loaded = new ArrayList<>();
            for (long[] p : merged) {
                long s = p[0];
                long e = p[1];
                String seq = readFastaSpan(fe, s, e);
                loaded.add(new LoadedSpan(s, e, seq));
            }
            loadedSpans.put(chr, loaded);
        }
    }
    private String readFastaSpan(FaiEntry fe, long s, long e) throws IOException {
        long length = e - s + 1;
        StringBuilder sb = new StringBuilder((int) length);
        long start0 = s - 1;
        long line = start0 / fe.lineBases;
        long byteOffset = fe.offset + line * fe.lineBytes + (start0 % fe.lineBases);
        raf.seek(byteOffset);
        long remaining = length;
        while (remaining > 0) {
            int b = raf.read();
            if (b == -1) break;
            char c = (char) b;
            if (c == '\n' || c == '\r') continue;
            sb.append(c);
            remaining--;
        }
        return sb.toString();
    }
    private void buildTranscriptSequences() {
        for (Transcript tr : idToTr.values()) {
            tr.exons.sort(Comparator.comparingLong(x -> x.start));
            StringBuilder sb = new StringBuilder();
            List<Block> blocks = new ArrayList<>();
            int tPos = 0;
            List<Exon> exs = tr.exons;
            for (Exon ex : exs) {
                List<LoadedSpan> spans = loadedSpans.get(ex.chr);
                if (spans == null) continue;
                for (LoadedSpan ls : spans) {
                    if (ls.end < ex.start || ls.start > ex.end) continue;

                    long takeStart = Math.max(ls.start, ex.start);
                    long takeEnd = Math.min(ls.end, ex.end);

                    String piece = ls.seq.substring((int) (takeStart - ls.start), (int) (takeEnd - ls.start + 1));
                    sb.append(piece);
                    blocks.add(new Block(tPos, tPos + piece.length(), (int) takeStart, (int) takeEnd));
                    tPos += piece.length();
                }
            }
            tr.sequence = sb.toString();
            tr.blocks = blocks;
            int tlen = tr.sequence.length();

            if (tr.strand == '-') {
                tr.sequence = reverseComplement(tr.sequence);
                Collections.reverse(blocks);

                for (Block b : blocks) {
                    int origLen = b.tEnd - b.tStart;
                    b.tStart = tlen - b.tEnd;
                    b.tEnd   = b.tStart + origLen;
                }
            }
        }
    }
    private void generateReads(int readLength, int frMean, int frSD,
                               double mutationRate, File outdir) throws IOException {

        File fw = new File(outdir, "fw.fastq");
        File rw = new File(outdir, "rw.fastq");
        File mapping = new File(outdir, "read.mappinginfo");

        try (BufferedWriter bwFw = new BufferedWriter(new OutputStreamWriter(new FileOutputStream(fw), StandardCharsets.US_ASCII));
             BufferedWriter bwRw = new BufferedWriter(new OutputStreamWriter(new FileOutputStream(rw), StandardCharsets.US_ASCII));
             BufferedWriter bwMap = new BufferedWriter(new OutputStreamWriter(new FileOutputStream(mapping), StandardCharsets.UTF_8))) {

            // Header write timing
            long headerStart = System.nanoTime();
            bwMap.write("readid\tchr_id\tgene_id\ttranscript_id\tfw_regvec\trw_regvec\tt_fw_regvec\tt_rw_regvec\tfw_mut\trw_mut\n");
            long headerEnd = System.nanoTime();

            NormalDistribution nd = new NormalDistribution(frMean, frSD);
            Random rng = new Random(42);
            int readId = 0;

            // Accumulators
            long tFragSelect = 0;
            long tSeqExtract = 0;
            long tMutate = 0;
            long tMapBlocks = 0;
            long tWrite = 0;

            for (Map.Entry<String, Integer> e : trToCount.entrySet()) {
                String trId = e.getKey();
                int cnt = e.getValue();

                Transcript tr = idToTr.get(trId);
                if (tr == null) continue;

                String tSeq = tr.sequence;
                int tlen = tSeq.length();
                if (tlen < readLength) continue;

                for (int i = 0; i < cnt; i++) {

                    int fragLen;
                    do {
                        fragLen = (int) Math.round(nd.sample());
                    } while (fragLen < readLength || fragLen > tlen);

                    int tStart = rng.nextInt(tlen - fragLen + 1);
                    int tEnd = tStart + fragLen;

                    String fragment = tSeq.substring(tStart, tEnd);
                    String fwSeq = fragment.substring(0, readLength);
                    String rwSeq = reverseComplement(fragment.substring(fragLen - readLength));

                    // --- Mutation ---
                    List<Integer> fwMut = new ArrayList<>();
                    List<Integer> rwMut = new ArrayList<>();
                    fwSeq = mutateAndCollect(fwSeq, mutationRate, rng, fwMut);
                    rwSeq = mutateAndCollect(rwSeq, mutationRate, rng, rwMut);

                    // --- Block mapping ---
                    List<int[]> fwBlocks = mapTranscriptRangeToGenomeBlocks(tr, tStart, tStart + readLength);
                    List<int[]> rwBlocks = mapTranscriptRangeToGenomeBlocks(tr, tEnd - readLength, tEnd);

                    // Pre-format strings
                    String fwRegVec = formatGenomicRegVec(fwBlocks);
                    String rwRegVec = formatGenomicRegVec(rwBlocks);

                    String tFwReg = formatTransRegVec(tStart, tStart + readLength);
                    String tRwReg = formatTransRegVec(tEnd - readLength, tEnd);

                    // --- Write FASTQ + mapping ---
                    String qual = repeatChar('I', readLength);

                    bwFw.write("@" + readId + "\n" + fwSeq + "\n+\n" + qual + "\n");
                    bwRw.write("@" + readId + "\n" + rwSeq + "\n+\n" + qual + "\n");
                    bwMap.write(readId + "\t" + tr.chr + "\t" + tr.geneId + "\t" + tr.id + "\t"
                            + fwRegVec + "\t" + rwRegVec + "\t"
                            + tFwReg + "\t" + tRwReg + "\t"
                            + joinInts(fwMut) + "\t" + joinInts(rwMut) + "\n");
                    readId++;
                }
            }
        }
    }

    private static String repeatChar(char c, int n) {
        char[] a = new char[n];
        Arrays.fill(a, c);
        return new String(a);
    }
    private static String joinInts(List<Integer> list) {
        if (list.isEmpty()) return "";
        return list.stream().map(Object::toString).collect(Collectors.joining(","));
    }
    private List<int[]> mapTranscriptRangeToGenomeBlocks(Transcript tr, int tStart, int tEnd) {
        List<int[]> res = new ArrayList<>();

        if (tStart < 0 || tEnd > tr.sequence.length()) {
            return Collections.emptyList();
        }

        for (Block b : tr.blocks) {
            if (tEnd <= b.tStart || tStart >= b.tEnd) continue;

            int overlapStart = Math.max(tStart, b.tStart);
            int overlapEnd   = Math.min(tEnd, b.tEnd);

            int offsetInBlock = overlapStart - b.tStart;

            int gStart, gEnd;

            if (tr.strand == '+') {
                gStart = b.gStart + offsetInBlock;
                gEnd   = b.gStart + (overlapEnd - b.tStart) - 1;

            } else {  // strand == '-'
                gStart = b.gEnd - offsetInBlock;
                gEnd   = b.gEnd - ((overlapEnd - b.tStart) - 1);
            }

            res.add(new int[]{gStart, gEnd});
        }
        return res;
    }
    private static String formatGenomicRegVec(List<int[]> blocks) {
        if (blocks.isEmpty()) return "";
        return blocks.stream()
                .map(b -> {
                    int start = Math.min(b[0], b[1]);
                    int end   = Math.max(b[0], b[1]) + 1; // 1-based
                    return start + "-" + end;
                })
                .collect(Collectors.joining("|"));
    }

    private static String formatTransRegVec(int tStart, int tEnd) {
        return tStart + "-" + tEnd;
    }
    private static String mutateAndCollect(String seq, double mutationRatePercent, Random rng, List<Integer> mutatedPositions) {
        char[] arr = seq.toCharArray();
        double rate = mutationRatePercent / 100.0;
        char[] bases = new char[]{'A', 'C', 'G', 'T'};
        int len = arr.length;
        int pos = 0;

        while (pos < len) {
            int skip = (int) Math.floor(Math.log(1 - rng.nextDouble()) / Math.log(1 - rate));
            pos += skip;
            if (pos >= len) break;

            char old = Character.toUpperCase(arr[pos]);
            char nb;
            do {
                nb = bases[rng.nextInt(4)];
            } while (nb == old);

            arr[pos] = nb;
            mutatedPositions.add(pos);

            pos++;
        }
        return new String(arr);
    }
    private static String reverseComplement(String seq) {
        StringBuilder sb = new StringBuilder(seq.length());
        for (int i = seq.length() - 1; i >= 0; i--) sb.append(complement(seq.charAt(i)));
        return sb.toString();
    }
    private static char complement(char c) {
        switch (Character.toUpperCase(c)) {
            case 'A':
                return 'T';
            case 'T':
                return 'A';
            case 'C':
                return 'G';
            case 'G':
                return 'C';
            default:
                return 'N';
        }
    }
    private void debugCheckTranscript(Transcript tr, Map<String, List<LoadedSpan>> chrToSpans) {
        System.out.println("\n[DEBUG CHECK TRANSCRIPT] " + tr.id + " strand=" + tr.strand);
        System.out.println("Transcript length = " + tr.sequence.length());

        for (Block b : tr.blocks) {
            System.out.println("Block: t=[" + b.tStart + "-" + b.tEnd + "] g=[" + b.gStart + "-" + b.gEnd + "]");

            // Extract transcript slice
            String tSlice = tr.sequence.substring(b.tStart, b.tEnd);
            System.out.println("  transcript slice len=" + tSlice.length());

            // Extract genomic slice using loaded spans
            String gSlice = extractGenomicSequence(tr.chr, b.gStart, b.gEnd, chrToSpans);
            if (gSlice == null) {
                System.out.println("  ❌ genomic sequence missing");
                continue;
            }

            // Strand handling
            if (tr.strand == '-') {
                gSlice = reverseComplement(gSlice);
            }

            System.out.println("  genomic slice len=" + gSlice.length());

            // Compare base-by-base
            int mismatches = 0;
            int limit = Math.min(tSlice.length(), gSlice.length());
            for (int i = 0; i < limit; i++) {
                if (tSlice.charAt(i) != gSlice.charAt(i)) {
                    if (mismatches < 10) {
                        System.out.println("     MISMATCH at block offset " + i +
                                ": tr=" + tSlice.charAt(i) +
                                " vs g=" + gSlice.charAt(i));
                    }
                    mismatches++;
                }
            }

            if (mismatches == 0) System.out.println("  ✔ MATCHES");
            else System.out.println("  ❌ mismatches: " + mismatches);
        }
    }
    private String extractGenomicSequence(String chr, long start, long end,
                                          Map<String, List<LoadedSpan>> chrToSpans) {

        List<LoadedSpan> spans = chrToSpans.get(chr);
        if (spans == null) return null;

        StringBuilder sb = new StringBuilder();
        for (LoadedSpan ls : spans) {
            if (end < ls.start) break;
            if (start > ls.end) continue;

            long s = Math.max(start, ls.start);
            long e = Math.min(end, ls.end);

            int offStart = (int)(s - ls.start);
            int offEnd   = (int)(e - ls.start);

            sb.append(ls.seq.substring(offStart, offEnd + 1));
        }

        return sb.toString();
    }
    private static void logMemory(String label) {
        Runtime rt = Runtime.getRuntime();
        long used = rt.totalMemory() - rt.freeMemory();
        System.out.printf("%s memory: %.2f MB%n", label, used / (1024.0 * 1024.0));
    }

}