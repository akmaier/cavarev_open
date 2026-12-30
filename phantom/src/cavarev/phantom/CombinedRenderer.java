package cavarev.phantom;

import java.nio.FloatBuffer;
import java.util.ArrayList;
import java.util.List;

import com.jogamp.opencl.CLBuffer;
import com.jogamp.opencl.CLContext;
import com.jogamp.opencl.CLDevice;
import com.jogamp.opencl.CLMemory.Mem;

import edu.stanford.rsl.conrad.data.numeric.Grid2D;
import edu.stanford.rsl.conrad.geometry.splines.TimeVariantSurfaceBSpline;
import edu.stanford.rsl.conrad.numerics.SimpleVector;
import edu.stanford.rsl.conrad.opencl.OpenCLEvaluatable;
import edu.stanford.rsl.conrad.opencl.OpenCLProjectionPhantomRenderer;
import edu.stanford.rsl.conrad.opencl.OpenCLUtil;
import edu.stanford.rsl.conrad.phantom.xcat.WholeBodyScene;
import edu.stanford.rsl.conrad.physics.PhysicalObject;
import edu.stanford.rsl.conrad.physics.materials.database.MaterialsDB;
import edu.stanford.rsl.conrad.utils.Configuration;

/**
 * CONRAD's append-buffer renderer for scenes in which every surface follows the cardiac cycle, the
 * breathing cycle or neither. Pixels hold the line integral of density in g/cm2.
 */
final class CombinedRenderer extends OpenCLProjectionPhantomRenderer {
	/** Density of water with the attenuation of the vessels, measured on the original CARD projections. */
	private static final float VESSEL_DENSITY = 12f;
	/** Tissue layers replace lung (priority 8) but no other organ. */
	private static final int LAYER_PRIORITY = 9;
	private static final int SAMPLES = 100; // per surface direction, as in the superclass

	/** Organs that move with the diaphragm like the heart does. */
	private static final String BELOW_DIAPHRAGM = ".*(LIVER|diaphragm|STOMACH|SPLEEN).*";

	enum Cycle {
		CARDIAC, BREATHING
	}

	private final WholeBodyScene all = new WholeBodyScene();
	private final List<TimeVariantSurfaceBSpline> cardiac = new ArrayList<>(), layers = new ArrayList<>();
	private final CavarevGeometry geometry;
	private CLContext context;
	private CLDevice device;

	CombinedRenderer(CavarevGeometry geometry) {
		this.geometry = geometry;
	}

	void add(WholeBodyScene scene, Cycle cycle) {
		for (TimeVariantSurfaceBSpline v : scene.getVariants()) {
			String name = v.getTitle();
			if (name.contains("small_intest_air")) continue; // the lumen is filled, not gas
			if (name.matches(".*(LUNG|LIVER|diaphragm|STOMACH|SPLEEN).*")) v = Anatomy.lift(v);
			if (name.contains("LARGE_INTEST_AIR")) v = Anatomy.grow(v, -Anatomy.BOWEL_WALL);
			if (name.matches(BELOW_DIAPHRAGM)) v = Anatomy.breathe(v, Breathing.CHEST, Breathing.DIAPHRAGM);
			if (name.contains("*BODY*")) v = Anatomy.scaleAxial(v, Anatomy.SKIN);
			TimeVariantSurfaceBSpline p = SceneFile.periodic(v);
			if (Anatomy.LAYER > 0 && name.matches(".*(Heartwall|atria-myo|\\*LIVER\\*|diaphragm).*")) {
				TimeVariantSurfaceBSpline layer = SceneFile.periodic(Anatomy.grow(v, Anatomy.LAYER));
				layers.add(layer);
				if (cycle == Cycle.CARDIAC) cardiac.add(layer);
			}
			if (name.contains("diaphragm")) continue; // filler below the lung: only its layer is drawn
			all.getVariants().add(p);
			if (cycle == Cycle.CARDIAC) cardiac.add(p);
		}
		all.getSplines().addAll(scene.getSplines());
	}

	@Override
	public void configure() throws Exception {
		all.setBackground(MaterialsDB.getMaterialWithName("vacuum"));
		all.createPhysicalObjects();
		for (TimeVariantSurfaceBSpline v : layers) {
			PhysicalObject o = new PhysicalObject();
			o.setNameString("tissue layer");
			o.setMaterial(MaterialsDB.getMaterialWithName("Water"));
			o.setShape(v);
			all.add(o, LAYER_PRIORITY);
		}
		context = OpenCLUtil.createContext();
		device = context.getMaxFlopsDevice();
		configure(all, context, device, true);
	}

	@Override
	protected void generateMuMap(CLContext context, CLDevice device) {
		mu = context.createFloatBuffer(phantom.size() + 1, Mem.READ_ONLY);
		FloatBuffer b = mu.getBuffer();
		b.put(0f);
		for (PhysicalObject o : phantom)
			b.put(o.getNameString().contains("CA") && o.getNameString().startsWith("/***") ? VESSEL_DENSITY
					: (float) o.getMaterial().getDensity());
		b.rewind();
		device.createCommandQueue().putWriteBuffer(mu, true).finish().release();
	}

	/**
	 * Render projection k. The heart follows the breathing by the given shift in world coordinates (mm).
	 */
	Grid2D render(int k, double heartPhase, double breathPhase, SimpleVector heartShift) {
		renderer.setProjectionMatrix(Configuration.getGlobalConfiguration().getGeometry().getProjectionMatrices()[k].computePMetric());
		boolean negativeDepth = Configuration.getGlobalConfiguration().getGeometry().getProjectionMatrices()[k].negativeDepth();
		CLBuffer<FloatBuffer> heartTime = null, breathTime = null;
		CLBuffer<FloatBuffer> fixed = OpenCLUtil.generateSamplingPoints(SAMPLES, SAMPLES, context, device);
		int id = 0;
		for (PhysicalObject o : phantom) {
			OpenCLEvaluatable s = clEvaluatables.get(id++);
			boolean beats = cardiac.contains(o.getShape());
			if (!s.isTimeVariant()) {
				s.evaluate(fixed, outputBuffer, SAMPLES, SAMPLES);
			} else {
				int states = ((TimeVariantSurfaceBSpline) o.getShape()).getNumberOfTimePoints();
				if (beats) {
					if (heartTime == null) heartTime = generateTimeSamplingPoints((float) SceneFile.parameter(heartPhase, states));
					s.evaluate(heartTime, outputBuffer);
				} else {
					if (breathTime == null) breathTime = generateTimeSamplingPoints((float) SceneFile.parameter(breathPhase, states));
					s.evaluate(breathTime, outputBuffer);
				}
			}
			if (beats) renderer.project(outputBuffer, heartShift);
			else renderer.project(outputBuffer);
			renderer.drawTrianglesGlobal(outputBuffer, screenBuffer, id, SAMPLES, SAMPLES, s.isClockwise() == negativeDepth ? -1 : 1);
		}
		evaluateAbsorptionModel(k);
		renderer.resetBuffers();
		fixed.release();
		if (heartTime != null) heartTime.release();
		if (breathTime != null) breathTime.release();
		Grid2D image = buffer.get(k);
		buffer.remove(k);
		double sad = Configuration.getGlobalConfiguration().getGeometry().getSourceToAxisDistance();
		PathLengthRenderer.toRayLength(image, geometry.matrices[k], geometry.sourceToAxis(k) / sad);
		return image;
	}
}
