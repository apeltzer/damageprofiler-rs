import java.io.BufferedReader;
import java.io.FileReader;
import java.io.PrintStream;
import java.util.AbstractCollection;
import java.util.HashMap;
import java.util.HashSet;
import java.util.Iterator;
import java.util.List;
import java.util.ArrayList;
import java.util.Set;

/**
 * Prints the order of the rows of editDistance.txt for lists of edit distances that are too
 * long to build: up to the largest list Java can hold, 2,147,483,647 reads. Run by
 * `cargo xtask golden` inside the DamageProfiler container.
 *
 * DamageProfiler 1.1 makes a HashSet from the sorted list of all edit distances, one per
 * read, and fills a HashMap with Double keys in the order of that set (see
 * EditDistances.java, which runs its statements on real lists). The set is given room for
 * as many elements as the list has, so its order depends on the number of reads. Here the
 * list is replaced by a collection that reports that number as its size and hands out each
 * distance once, in ascending order. For a set this is the same as the sorted list: adding
 * a value again changes nothing, which EditDistances.java shows on short lists.
 *
 * Input: one case per line, the number of reads, then the distinct distances in ascending
 * order, separated by spaces.
 * Output: per case the rows on one line, as distances separated by spaces. A case that Java
 * cannot carry out gives the name of the exception.
 */
public class EditDistanceOrderLarge {
    static class Reads extends AbstractCollection<Integer> {
        private final int size;
        private final List<Integer> distinct;

        Reads(int size, List<Integer> distinct) {
            this.size = size;
            this.distinct = distinct;
        }

        @Override
        public int size() {
            return size;
        }

        @Override
        public Iterator<Integer> iterator() {
            return distinct.iterator();
        }
    }

    public static void main(String[] args) throws Exception {
        PrintStream out = new PrintStream(System.out, false, "UTF-8");
        try (BufferedReader in = new BufferedReader(new FileReader(args[0]))) {
            String line;
            while ((line = in.readLine()) != null) {
                String[] items = line.split(" ");
                int reads = Integer.parseInt(items[0]);
                List<Integer> distinct = new ArrayList<>();
                for (int i = 1; i < items.length; i++) {
                    distinct.add(Integer.parseInt(items[i]));
                }
                StringBuilder rows = new StringBuilder();
                try {
                    Set<Integer> distances_sorted = new HashSet<>(new Reads(reads, distinct));
                    HashMap<Double, Integer> edit_occurrences_map = new HashMap<>();
                    for (double dist : distances_sorted) {
                        edit_occurrences_map.put(dist, 0);
                    }
                    for (double dist : edit_occurrences_map.keySet()) {
                        rows.append(dist + " ");
                    }
                } catch (Throwable problem) {
                    rows.append(problem.getClass().getName());
                }
                out.print(rows.toString().trim() + "\n");
                out.flush();
            }
        }
    }
}
