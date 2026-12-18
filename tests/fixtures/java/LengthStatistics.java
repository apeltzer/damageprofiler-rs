import java.io.BufferedReader;
import java.io.FileReader;
import java.io.PrintStream;
import java.util.HashMap;

import org.apache.commons.math3.stat.descriptive.DescriptiveStatistics;

/**
 * Prints the summary statistics of read lengths as DamageProfiler 1.1 computes them, and
 * the order in which its hash maps hand out the lengths. Run by `cargo xtask golden`
 * inside the DamageProfiler container with the tool's jar on the class path, so the
 * HashMap is that of the same Java runtime and the statistics come from the same
 * commons-math3 3.5 classes.
 *
 * The two loops over the maps are those of OutputGenerator.computeSummaryMetrics in
 * DamageProfiler (GPL-3.0), and the maps are filled as LengthDistribution.fillDistributionTable
 * fills them: a length is inserted when it is first seen, and only its count changes later.
 *
 * Input: one case per line, "forward|reverse", each side a list of length x count items
 * separated by spaces, in the order in which the lengths are first seen: "50x3 66x1|31x7".
 * Output: the keys of the forward map in iteration order, those of the reverse map, then
 * mean, standard deviation and median, separated by tabs.
 */
public class LengthStatistics {
    static HashMap<Integer, Integer> fill(String list) {
        HashMap<Integer, Integer> map = new HashMap<>();
        if (list.isEmpty()) {
            return map;
        }
        String[] items = list.split(" ");
        for (String item : items) {
            int length = Integer.parseInt(item.substring(0, item.indexOf('x')));
            if (map.containsKey(length)) {
                throw new IllegalArgumentException("length listed twice: " + length);
            }
            map.put(length, 1);
        }
        for (String item : items) {
            int x = item.indexOf('x');
            map.put(Integer.parseInt(item.substring(0, x)), Integer.parseInt(item.substring(x + 1)));
        }
        return map;
    }

    static String keys(HashMap<Integer, Integer> map) {
        StringBuilder text = new StringBuilder();
        for (int key : map.keySet()) {
            if (text.length() > 0) {
                text.append(',');
            }
            text.append(key);
        }
        return text.toString();
    }

    public static void main(String[] args) throws Exception {
        PrintStream out = new PrintStream(System.out, false, "UTF-8");
        try (BufferedReader in = new BufferedReader(new FileReader(args[0]))) {
            String line;
            while ((line = in.readLine()) != null) {
                int bar = line.indexOf('|');
                HashMap<Integer, Integer> forwardMap = fill(line.substring(0, bar));
                HashMap<Integer, Integer> reverseMap = fill(line.substring(bar + 1));

                DescriptiveStatistics descriptiveStatistics = new DescriptiveStatistics();

                for (int key : forwardMap.keySet()){
                    int occurences = forwardMap.get(key);
                    for (int i = 0; i <= occurences; i++) {
                        descriptiveStatistics.addValue(key);
                    }
                }

                for (int key : reverseMap.keySet()){
                    int occurences = reverseMap.get(key);
                    for (int i = 0; i <= occurences; i++) {
                        descriptiveStatistics.addValue(key);
                    }
                }

                out.print(keys(forwardMap) + "\t" + keys(reverseMap) + "\t"
                        + descriptiveStatistics.getMean() + "\t"
                        + descriptiveStatistics.getStandardDeviation() + "\t"
                        + descriptiveStatistics.getPercentile(50) + "\n");
            }
        }
        out.flush();
    }
}
