import java.io.BufferedReader;
import java.io.FileReader;
import java.io.PrintStream;
import java.util.ArrayList;
import java.util.Collections;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Set;

/**
 * Prints the rows of editDistance.txt as DamageProfiler 1.1 writes them, for lists of edit
 * distances. Run by `cargo xtask golden` inside the DamageProfiler container, so the hash
 * set and hash map are those of the same Java runtime.
 *
 * The statements between the two marks are those of OutputGenerator.writeEditDistance in
 * DamageProfiler (GPL-3.0), with the file writer replaced by a string.
 *
 * Input: one case per line, a list of distance x count items separated by spaces, one read
 * after the other: "0x3 2x1 0x1" is the list 0, 0, 0, 2, 0.
 * Output: the rows of the table on one line, as distance:occurrences separated by spaces.
 */
public class EditDistances {
    public static void main(String[] args) throws Exception {
        PrintStream out = new PrintStream(System.out, false, "UTF-8");
        try (BufferedReader in = new BufferedReader(new FileReader(args[0]))) {
            String line;
            while ((line = in.readLine()) != null) {
                List<Integer> editDistances = new ArrayList<>();
                if (!line.isEmpty()) {
                    for (String item : line.split(" ")) {
                        int x = item.indexOf('x');
                        int distance = Integer.parseInt(item.substring(0, x));
                        int count = Integer.parseInt(item.substring(x + 1));
                        for (int i = 0; i < count; i++) {
                            editDistances.add(distance);
                        }
                    }
                }
                StringBuilder rows = new StringBuilder();

                // --- from OutputGenerator.writeEditDistance
                Collections.sort(editDistances);
                Set<Integer> distances_sorted = new HashSet<>(editDistances);
                HashMap<Double, Integer> edit_occurrences_map = new HashMap<>();
                for(double dist : distances_sorted){
                    int occurrences = Collections.frequency(editDistances, dist);
                    edit_occurrences_map.put(dist, occurrences);
                }
                for(double dist : edit_occurrences_map.keySet())
                    rows.append(dist + ":" + edit_occurrences_map.get(dist) + " ");
                // ---

                out.print(rows.toString().trim() + "\n");
            }
        }
        out.flush();
    }
}
