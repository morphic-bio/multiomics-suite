// Prints values of java.util.Random for the unit test of the translated generator.
import java.util.Random;

public class JavaRandomValues {
  public static void main(String[] a) {
    long[] seeds = {0L, 1L, 42L, -7L, 1099511627779L};
    int[] bounds = {10, 1 << 20, 1000003, 2147483647, 3, 1};
    for (long seed : seeds) {
      Random r = new Random(seed);
      StringBuilder sb = new StringBuilder();
      sb.append(seed);
      for (int rep = 0; rep < 2; rep++)
        for (int b : bounds) sb.append(' ').append(r.nextInt(b));
      for (int k = 0; k < 3; k++) sb.append(' ').append(Double.toHexString(r.nextDouble()));
      System.out.println(sb);
    }
  }
}
