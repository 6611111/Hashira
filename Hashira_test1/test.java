import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.*;
import java.math.BigInteger;


public class Main {
    public static void main(String[] args) throws Exception {
        String filename = "input.json";
        if (args.length > 0) filename = args[0];

        String json = new String(Files.readAllBytes(Paths.get(filename)), "UTF-8");

        // Extract n and k from "keys" object
        Matcher km = Pattern.compile("\"k\"\\s*:\\s*(\\d+)").matcher(json);
        Matcher nm = Pattern.compile("\"n\"\\s*:\\s*(\\d+)").matcher(json);
        if (!km.find() || !nm.find()) {
            System.err.println("Could not find n or k in JSON (look for keys.n and keys.k)");
            return;
        }
        int n = Integer.parseInt(nm.group(1));
        int k = Integer.parseInt(km.group(1));

        // Pattern to match:  "xValue": { "base": "B", "value": "V" }
        Pattern entryPattern = Pattern.compile(
            "\"(\\-?\\d+)\"\\s*:\\s*\\{[^}]*?\"base\"\\s*:\\s*\"(\\d+)\"[^}]*?\"value\"\\s*:\\s*\"([^\"]+)\"[^}]*?\\}",
            Pattern.DOTALL
        );
        Matcher entryMatcher = entryPattern.matcher(json);

        List<BigInteger> xs = new ArrayList<>();
        List<BigInteger> ys = new ArrayList<>();

        while (entryMatcher.find()) {
            String xStr = entryMatcher.group(1);
            String baseStr = entryMatcher.group(2);
            String valStr = entryMatcher.group(3);

            int base = Integer.parseInt(baseStr);
            BigInteger xVal = new BigInteger(xStr);
            BigInteger yVal = new BigInteger(valStr, base); // decode from given base

            xs.add(xVal);
            ys.add(yVal);
        }

        if (xs.size() < k) {
            System.err.println("Not enough roots in JSON. Found: " + xs.size());
            return;
        }

        // Build Vandermonde matrix using first k roots
        int degree = k - 1;
        double[][] A = new double[k][k];
        double[] B = new double[k];
        for (int i = 0; i < k; i++) {
            double xi = xs.get(i).doubleValue();
            for (int j = 0; j < k; j++) {
                A[i][j] = Math.pow(xi, degree - j);
            }
            B[i] = ys.get(i).doubleValue();
        }

        double[] coeffs = solveGaussian(A, B);
        long cRounded = Math.round(coeffs[k - 1]);
        System.out.println(cRounded);
    }

    // Gaussian elimination solver
    public static double[] solveGaussian(double[][] A, double[] B) {
        int n = B.length;
        for (int p = 0; p < n; p++) {
            // Pivot
            int max = p;
            for (int i = p + 1; i < n; i++) {
                if (Math.abs(A[i][p]) > Math.abs(A[max][p])) {
                    max = i;
                }
            }
            double[] tempA = A[p]; A[p] = A[max]; A[max] = tempA;
            double tempB = B[p]; B[p] = B[max]; B[max] = tempB;

            if (Math.abs(A[p][p]) < 1e-15) {
                System.err.println("Warning: pivot is near zero at row " + p);
            }

            // Eliminate
            for (int i = p + 1; i < n; i++) {
                double alpha = A[i][p] / A[p][p];
                B[i] -= alpha * B[p];
                for (int j = p; j < n; j++) {
                    A[i][j] -= alpha * A[p][j];
                }
            }
        }

        // Back substitution
        double[] x = new double[n];
        for (int i = n - 1; i >= 0; i--) {
            double sum = 0;
            for (int j = i + 1; j < n; j++) {
                sum += A[i][j] * x[j];
            }
            x[i] = (B[i] - sum) / A[i][i];
        }
        return x;
    }
}
