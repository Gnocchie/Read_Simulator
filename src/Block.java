public class Block {
    int tStart; // 0-based inclusive in transcript
    int tEnd;   // 0-based exclusive in transcript
    int gStart; // 1-based inclusive in genome
    int gEnd;   // 1-based inclusive in genome
    public Block(int tStart, int tEnd, int gStart, int gEnd) {
        this.tStart = tStart; this.tEnd = tEnd; this.gStart = gStart; this.gEnd = gEnd;
    }
    public String toString(){
        String line = "";
        line += "Transcript with: " + tStart + " - " + tEnd + "\n";
        line += "Genome with: " + gStart + " - " + gEnd;
        return line;
    }
}
