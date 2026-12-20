import java.io.BufferedReader;
import java.io.FileReader;
import java.io.PrintStream;

/**
 * Prints the colour DamageProfiler 1.1 draws for a value of its options -color_c_t,
 * -color_g_a, -color_insertions, -color_deletions and -color_other. Run by `cargo xtask golden`
 * inside the DamageProfiler container, with the tool's jar on the class path, so that the
 * colour parser is the JavaFX of the tool.
 *
 * DamageProfiler reads an option with javafx.scene.paint.Color.web (UserOptionsParser) and
 * turns it into the java.awt.Color of its charts with the constructor that takes four floats
 * (LinePlot). The defaults are the constants of Communicator.
 *
 * Input: one value per line, as it would follow the option.
 * Output: one line per value, the value, a tab, and either red, green, blue and alpha from 0
 * to 255 separated by spaces, or "error" and the name of the exception. The five defaults
 * come first, named "default C>T" and so on.
 */
public class Colours {
    static String awt(javafx.scene.paint.Color colour) {
        java.awt.Color drawn = new java.awt.Color((float) colour.getRed(),
                (float) colour.getGreen(),
                (float) colour.getBlue(),
                (float) colour.getOpacity());
        return drawn.getRed() + " " + drawn.getGreen() + " " + drawn.getBlue() + " " + drawn.getAlpha();
    }

    public static void main(String[] args) throws Exception {
        PrintStream out = new PrintStream(System.out, false, "UTF-8");
        out.println("default C>T\t" + awt(javafx.scene.paint.Color.RED));
        out.println("default G>A\t" + awt(javafx.scene.paint.Color.BLUE));
        out.println("default insertions\t" + awt(javafx.scene.paint.Color.valueOf("FF00FF")));
        out.println("default deletions\t" + awt(javafx.scene.paint.Color.GREEN));
        out.println("default other\t" + awt(javafx.scene.paint.Color.GREY));
        try (BufferedReader in = new BufferedReader(new FileReader(args[0]))) {
            String line;
            while ((line = in.readLine()) != null) {
                String drawn;
                try {
                    drawn = awt(javafx.scene.paint.Color.web(line));
                } catch (Exception e) {
                    drawn = "error " + e.getClass().getSimpleName();
                }
                out.println(line + "\t" + drawn);
            }
        }
        out.flush();
    }
}
