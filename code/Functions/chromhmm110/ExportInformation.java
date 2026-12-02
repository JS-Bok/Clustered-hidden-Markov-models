import edu.mit.compbio.ChromHMM.ChromHMM;
import java.awt.Color;
import java.io.File;
import java.io.PrintWriter;
import java.lang.reflect.Field;

/** Export Roadmap's native information initialization before any EM or reordering. */
public final class ExportInformation {
    private static Object field(ChromHMM model, String name) throws Exception {
        Field f = ChromHMM.class.getDeclaredField(name);
        f.setAccessible(true);
        return f.get(model);
    }

    private static void row(PrintWriter out, String label, double[] values) {
        out.print(label);
        for (double v : values) out.print("\t" + Double.toString(v));
        out.println();
    }

    public static void main(String[] args) throws Exception {
        int states = Integer.parseInt(args[3]);
        ChromHMM model = new ChromHMM(args[0], args[1], args[2], null, states, 999, 0,
            null, .02, .5, .02, 200, .001, -1, false, false, false,
            Integer.parseInt(args[4]), "", 1, true, 8, Color.BLUE, false, 1);
        model.informationInitializeNested();
        double[] pi = (double[])field(model, "probinit");
        double[][] A = (double[][])field(model, "transitionprobs");
        double[][][] E = (double[][][])field(model, "emissionprobs");
        String[] marks = (String[])field(model, "datasets");
        try (PrintWriter out = new PrintWriter(new File(args[1], "information.tsv"), "UTF-8")) {
            out.println("mark\t" + String.join("\t", marks));
            row(out, "pi", pi);
            for (int i = 0; i < states; i++) {
                row(out, "transition", A[i]);
                double[] p = new double[marks.length];
                for (int j = 0; j < p.length; j++) p[j] = E[i][j][1];
                row(out, "emission", p);
            }
            if (out.checkError()) throw new java.io.IOException("Cannot write initial parameters");
        }
    }
}
