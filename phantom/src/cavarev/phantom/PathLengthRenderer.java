package cavarev.phantom;

import java.nio.FloatBuffer;

import com.jogamp.opencl.CLContext;
import com.jogamp.opencl.CLDevice;
import com.jogamp.opencl.CLMemory.Mem;

import edu.stanford.rsl.conrad.data.numeric.Grid2D;
import edu.stanford.rsl.conrad.opencl.OpenCLProjectionPhantomRenderer;

/** CONRAD's append-buffer renderer with unit absorption, so that pixels hold the path length in mm. */
final class PathLengthRenderer extends OpenCLProjectionPhantomRenderer {
	@Override
	protected void generateMuMap(CLContext context, CLDevice device) {
		mu = context.createFloatBuffer(phantom.size() + 1, Mem.READ_ONLY);
		FloatBuffer b = mu.getBuffer();
		b.put(0f);
		while (b.hasRemaining()) b.put(10f); // the kernel divides by 10 (mm to cm)
		b.rewind();
		device.createCommandQueue().putWriteBuffer(mu, true).finish().release();
	}

	/**
	 * CONRAD measures depth along the principal axis and scales it with one source-to-axis distance
	 * for the whole scan. Convert to true length along the ray of each pixel.
	 */
	static void toRayLength(Grid2D image, double[] p, double scale) {
		// ray direction for pixel (u,v): cross product of the planes (row0 - u row2) and (row1 - v row2)
		double n = Math.sqrt(p[8] * p[8] + p[9] * p[9] + p[10] * p[10]);
		for (int v = 0; v < image.getHeight(); v++) {
			double b0 = p[4] - v * p[8], b1 = p[5] - v * p[9], b2 = p[6] - v * p[10];
			for (int u = 0; u < image.getWidth(); u++) {
				float f = image.getAtIndex(u, v);
				if (f == 0) continue;
				double a0 = p[0] - u * p[8], a1 = p[1] - u * p[9], a2 = p[2] - u * p[10];
				double d0 = a1 * b2 - a2 * b1, d1 = a2 * b0 - a0 * b2, d2 = a0 * b1 - a1 * b0;
				double cos = Math.abs(d0 * p[8] + d1 * p[9] + d2 * p[10])
						/ (n * Math.sqrt(d0 * d0 + d1 * d1 + d2 * d2));
				image.setAtIndex(u, v, (float) (f * scale / cos));
			}
		}
	}
}
