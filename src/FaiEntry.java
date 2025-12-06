public class FaiEntry {
    String name;
    long length;
    long offset;
    int lineBases;
    int lineBytes;
    public FaiEntry(String name, long length, long offset, int lineBases, int lineBytes) {
        this.name=name; this.length=length; this.offset=offset; this.lineBases=lineBases; this.lineBytes=lineBytes;
    }
}
