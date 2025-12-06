public class LoadedSpan {
    public long start; // 1-based inclusive
    public long end;   // 1-based inclusive
    public String seq; // sequence

    public LoadedSpan(long start, long end, String seq) {
        this.start = start;
        this.end = end;
        this.seq = seq;
    }
}