package cavarev.phantom;

import java.io.IOException;
import java.io.Reader;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Properties;

import edu.stanford.rsl.conrad.geometry.shapes.simple.PointND;

/** Similarity transform from XCAT heart coordinates to CAVAREV world coordinates (mm): M (x - c) + t. */
final class Pose {
	private final double[] m, c, t;

	Pose(Path file) throws IOException {
		Properties p = new Properties();
		try (Reader r = Files.newBufferedReader(file)) {
			p.load(r);
		}
		m = parse(p, "matrix", 9);
		c = parse(p, "centre", 3);
		t = parse(p, "translation", 3);
	}

	private static double[] parse(Properties p, String key, int n) throws IOException {
		String[] s = p.getProperty(key, "").trim().split("\\s+");
		if (s.length != n) throw new IOException("pose file: '" + key + "' needs " + n + " numbers");
		double[] v = new double[n];
		for (int i = 0; i < n; i++) v[i] = Double.parseDouble(s[i]);
		return v;
	}

	PointND apply(PointND x) {
		double[] o = new double[3];
		for (int r = 0; r < 3; r++) {
			o[r] = t[r];
			for (int k = 0; k < 3; k++) o[r] += m[3 * r + k] * (x.get(k) - c[k]);
		}
		return new PointND(o);
	}
}
