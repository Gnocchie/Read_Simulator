import java.util.ArrayList;
import java.util.List;

public class Transcript {
    String id;
    String geneId;
    String chr;
    char strand;
    List<Exon> exons = new ArrayList<>();

    // filled later
    String sequence; // transcript sequence (concatenated exons)
    List<Block> blocks; // transcript->genome mapping blocks

}
