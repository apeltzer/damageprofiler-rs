import java.io.BufferedReader;
import java.io.FileReader;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.util.Locale;

/**
 * Prints how the JDK formats a list of doubles, in the three ways DamageProfiler 1.1
 * writes numbers. Run by `cargo xtask golden` inside the container the Java tool runs
 * in, so the result is that of the same runtime.
 *
 * Input: one double per line as the 16 hexadecimal digits of its bit pattern.
 * Output: bits, Double.toString, String.format("%.6f"), BigDecimal.valueOf().toPlainString(),
 * separated by tabs. Where BigDecimal refuses the value, the last column is "!".
 */
public class Format {
    public static void main(String[] args) throws Exception {
        // DamageProfiler sets this before it writes its tables.
        Locale.setDefault(Locale.US);
        PrintStream out = new PrintStream(System.out, false, "UTF-8");
        try (BufferedReader in = new BufferedReader(new FileReader(args[0]))) {
            String line;
            while ((line = in.readLine()) != null) {
                if (line.isEmpty()) {
                    continue;
                }
                double d = Double.longBitsToDouble(Long.parseUnsignedLong(line, 16));
                String plain;
                try {
                    plain = BigDecimal.valueOf(d).toPlainString();
                } catch (NumberFormatException e) {
                    plain = "!";
                }
                out.print(line + "\t" + Double.toString(d) + "\t" + String.format("%.6f", d) + "\t" + plain + "\n");
            }
        }
        out.flush();
    }
}
