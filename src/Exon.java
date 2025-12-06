public class Exon {
    String chr;
    long start; // 1-based inclusive
    long end;   // 1-based inclusive
    public Exon(String chr, long start, long end) {
        this.chr = chr; this.start = start; this.end = end;
    }
}
