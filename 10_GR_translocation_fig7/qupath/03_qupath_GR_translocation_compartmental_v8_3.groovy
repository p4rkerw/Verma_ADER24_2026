// QuPath Step 3 v8.3: mCherry-GR compartment and translocation measurement
// -----------------------------------------------------------------------------
// Biological question:
//   What fraction of locally detected mCherry-GR overlaps the DAPI-defined
//   nucleus, and what fraction remains in a perinuclear or distal outer region?
//
// Calibrated measurement design:
//   1. Use existing DAPI detections only as nucleus anchors.
//   2. Exclude irregular/merged DAPI objects from the primary analysis.
//   3. Detect mCherry-positive pixels with a local background threshold.
//   4. Partition signal into four non-overlapping compartments:
//        A. strict DAPI-overlap nucleus
//        B. narrow 0-2 px boundary uncertainty band
//        C. 2-20 px perinuclear ring band
//        D. 20-70 px distal cytosol
//   5. Keep a transparent GR-expression QC flag so DAPI nuclei with little or
//      no mCherry do not masquerade as non-translocated cells.
//
// Primary continuous readouts:
//   Step3 v7 GR translocation: edge-tolerant nuclear fraction
//   Step3 v8 GR translocation: nuclear enrichment index
//
// Interpretation:
//   The v7 fraction partitions integrated threshold-positive local GR.
//   The v8 enrichment index compares nuclear and outer positive-signal
//   concentrations and is less sensitive to the larger area of the outer ROI.
//   Raw intensities must not be compared across images with different exposure,
//   gain, or binning; these within-cell ratios remain interpretable.
//
// eGFP reporter readout:
//   A 3-channel image whose filename contains eGFP uses channel 2 as the eGFP
//   reporter. This includes eGFP-DCLK1 constructs and the eGFP empty-vector
//   backbone control. Reporter-expression QC is applied to every such image;
//   DCLK1 localization/overlap measurements remain specific to DCLK1 images.
//
// v8.2 publication-audit additions:
//   1. Preserve the established threshold-positive nuclear-fraction endpoint.
//   2. Add mCherry saturation QC and incorporate it into v8.2 eligibility.
//   3. Export edge/completeness and ownership diagnostics.
//   4. Add all-background-subtracted-signal nuclear-fraction sensitivity
//      endpoints that do not use the within-cell p99 positive-pixel cutoff.
//   5. Preserve v8 and v8.1 eligibility fields for transparent comparison.
//   6. Process independent cell objects concurrently without changing any
//      pixel scan, threshold, compartment, or output measurement.
//
// v8.3 empty-vector-control addition:
//   Recognize "pcDNA3.1-C-eGFP-Backbone" as a cotransfection control and apply
//   the same construct-neutral eGFP reporter-expression gate used for tagged
//   DCLK1 conditions. GR segmentation and all GR measurements are unchanged.
//
// v7.1 performance change retained:
//   The nearest-nucleus ownership map is calculated once per object and reused
//   by every compartment and channel. Positive-pixel masks no longer repeat the
//   nearest-nucleus search. Measurement definitions are unchanged from v7.
// -----------------------------------------------------------------------------

import qupath.lib.regions.RegionRequest
import qupath.imagej.tools.IJTools
import qupath.lib.objects.PathCellObject
import qupath.lib.roi.RoiTools
import qupath.lib.roi.RoiTools.CombineOp
import ij.process.ByteProcessor
import java.text.SimpleDateFormat
import java.net.URLDecoder
import java.util.concurrent.Callable
import java.util.concurrent.Executors
import java.util.concurrent.TimeUnit
import groovy.transform.Field

// ============================== USER SETTINGS ===============================

@Field final double DOWNSAMPLE = 1.0

// Each cell is independent, so cell measurements can use multiple CPU cores.
// Sixteen workers suits the current 32-logical-processor workstation while
// leaving capacity for QuPath and image decoding. It balances speed, memory,
// and image reads. Increase the cap only if the workstation has ample RAM and fast local
// storage. Set to 1 for exact serial troubleshooting.
@Field final int MAX_PARALLEL_OBJECT_THREADS = 16

// Geometry is intentionally explicit. The old 8 px nuclear expansion could
// absorb a true perinuclear ring into the nuclear numerator.
@Field final double NUCLEAR_EDGE_TOLERANCE_PX = 2.0
@Field final double PERINUCLEAR_RING_OUTER_RADIUS_PX = 20.0
@Field final double OUTER_SIGNAL_RADIUS_FROM_DAPI_PX = 70.0
@Field final double BACKGROUND_RADIUS_FROM_DAPI_PX = 130.0
@Field final double REQUEST_MARGIN_PX = 20.0

// Local thresholding. Positive pixels are called relative to each object's local
// background and high-signal percentile, not by a global threshold.
@Field final double BACKGROUND_PERCENTILE = 10.0
@Field final double SIGNAL_HIGH_PERCENTILE = 99.0
@Field final double POSITIVE_DYNAMIC_RANGE_FRACTION = 0.15
@Field final double MIN_POSITIVE_ABOVE_BACKGROUND = 8.0

// Provisional expression-QC thresholds. These do not erase measurements; they
// create review/eligibility flags. The two alternative signal criteria retain
// both broad dim expression and narrow bright rings.
@Field final double MIN_EXPRESSION_DYNAMIC_RANGE = 16.0
@Field final double MIN_EXPRESSION_POSITIVE_AREA_FRACTION = 0.15
@Field final double MIN_EXPRESSION_SIGNAL_BURDEN = 5.0

// Condition-blind robust GR gate, calibrated jointly against 06192026 and
// 07072026. Dividing signal burden by the local p99-p10 range makes the gate
// insensitive to multiplicative exposure/gain changes. A 0.10 cutoff removes
// obvious mCherry-negative DAPI nuclei while preserving the 06192026 controls
// and every manually validated DCLK1-L +DEX ring cell.
@Field final double MIN_RELATIVE_GR_SIGNAL_BURDEN = 0.10

// Saturated mCherry pixels cannot support reliable compartment ratios. The
// threshold is inferred from the image bit depth unless explicitly supplied.
// The 2% limit matches the existing Step 2 saturation-review convention.
@Field final double MCHERRY_SATURATION_ABSOLUTE_THRESHOLD = -1.0
@Field final double MAX_MCHERRY_SATURATED_FRACTION = 0.02

// DAPI quality filter to exclude stacked/merged/irregular nuclei.
@Field final double MIN_DAPI_CIRCULARITY = 0.60
@Field final double MAX_DAPI_ASPECT_RATIO = 1.90
@Field final double MIN_DAPI_AREA_PX2 = 200.0
@Field final double MAX_DAPI_AREA_PX2 = 200000.0

// Nearest-nucleus ownership reduces contamination from neighboring cells.
@Field final double OWNERSHIP_MARGIN_PX = 2.0

// Review flags are aids, not substitutes for the continuous measurements.
@Field final double TRANSLOCATED_NUCLEAR_FRACTION_REVIEW_CUTOFF = 0.70
@Field final double OUTER_RETAINED_FRACTION_REVIEW_CUTOFF = 0.30
@Field final int RING_ANGULAR_SECTORS = 36
@Field final int MIN_RING_POSITIVE_PIXELS_PER_SECTOR = 10
@Field final double MIN_RING_POSITIVE_FRACTION_PER_SECTOR = 0.05
@Field final double RING_REVIEW_MIN_TOTAL_GR_FRACTION = 0.10
@Field final double RING_REVIEW_MIN_ENRICHMENT_RATIO = 1.50
@Field final double RING_REVIEW_MIN_ANGULAR_COVERAGE = 0.25

// Export root is inferred from the image path:
// <parent of dated image folder>/qupath_exports/<date>/Step 3
@Field final String EXPORT_FOLDER_NAME = "qupath_exports"
// Force all current-workstation exports to the D: project root, including
// project entries whose stored source URI still points to the former E: drive.
// Set to an empty string only if path-based inference is deliberately wanted.
@Field final String EXPORT_ROOT_OVERRIDE = "path/to/qupath_exports"
@Field final boolean SAVE_IMAGE_DATA = true

// =============================================================================

setImageType('FLUORESCENCE')

def imageData = getCurrentImageData()
if (imageData == null) {
    println "ERROR: No image is open. Open a project image before running Step 3."
    return
}
def server = imageData.getServer()
String serverPath = server.getPath()
String imageName = getProjectEntry()?.getImageName() ?: server.getMetadata().getName()
String experimentFolder = inferExperimentFolder(serverPath, imageName)
String exportRootPath = EXPORT_ROOT_OVERRIDE?.trim() ?
        new File(EXPORT_ROOT_OVERRIDE).getAbsolutePath() :
        inferExportRootPath(serverPath, imageName)
String exportFolderPath = new File(new File(exportRootPath, experimentFolder), "Step 3").getAbsolutePath()

println "========== Step 3 v8.3: GR compartments and translocation =========="
println "Image: ${imageName}"
println "Image size: ${server.getWidth()} x ${server.getHeight()} px"
println "Export folder: ${exportFolderPath}"

def channelNames = getChannelNames(server)
int nChannels = channelNames.size()
channelNames.eachWithIndex { ch, i -> println "  Channel ${i + 1}: ${ch}" }

String lowerImageName = imageName.toLowerCase()
boolean imageHasMcherryGr = lowerImageName.contains("mcherry-gr") || lowerImageName.contains("mcherry_gr")
boolean imageHasEgfpReporter = lowerImageName.contains("egfp")
boolean imageHasEgfpDclk1 = imageHasEgfpReporter && lowerImageName.contains("dclk1")
boolean imageHasEgfpBackbone = imageHasEgfpReporter && lowerImageName.contains("backbone")
if (!imageHasMcherryGr) {
    println "This image does not contain mCherry-GR in the filename. Step 3 GR translocation measurement skipped."
    return
}

if (nChannels < 2) {
    println "ERROR: Need at least 2 channels: mCherry-GR and DAPI."
    return
}

int mcherryChannelNum = 1
int egfpChannelNum = (nChannels >= 3 && imageHasEgfpReporter) ? 2 : -1
int dapiChannelNum = nChannels >= 3 ? 3 : 2
boolean hasEgfpReporter = egfpChannelNum > 0
boolean hasEgfpDclk1 = hasEgfpReporter && imageHasEgfpDclk1

println "Channel assignment:"
println "  mCherry-GR = channel ${mcherryChannelNum} (${channelNames[mcherryChannelNum - 1]})"
if (hasEgfpReporter)
    println "  eGFP reporter = channel ${egfpChannelNum} (${channelNames[egfpChannelNum - 1]})"
println "  DAPI = channel ${dapiChannelNum} (${channelNames[dapiChannelNum - 1]})"
println "  eGFP reporter type = ${hasEgfpDclk1 ? 'DCLK1 construct' : (imageHasEgfpBackbone ? 'empty-vector backbone' : 'other eGFP reporter')}"

String constructGroup = inferConstructGroup(imageName, nChannels)
String dexGroup = inferDexCondition(imageName)
println "Construct group from filename: ${constructGroup}"
println "DEX group from filename: ${dexGroup}"

def detections = getDetectionObjects().findAll { getNucleusOrObjectROI(it) != null }
if (detections.isEmpty()) {
    println "ERROR: No DAPI nucleus detections found. Run DAPI detection first."
    return
}
println "DAPI detections found: ${detections.size()}"

def objectInfos = []
int objectNo = 1
for (def det : detections) {
    def roi = getNucleusOrObjectROI(det)
    objectInfos << [
            det: det,
            objectNo: objectNo,
            roi: roi,
            cx: roi.getCentroidX(),
            cy: roi.getCentroidY()
    ]
    objectNo++
}

def rows = []
int dapiPassCount = 0
int grEligibleCount = 0
int reviewOrExcludeCount = 0
long runStartedNanos = System.nanoTime()
int availableCpuThreads = Runtime.getRuntime().availableProcessors()
int objectThreadCount = Math.max(
        1,
        Math.min(Math.min(MAX_PARALLEL_OBJECT_THREADS, availableCpuThreads), objectInfos.size())
)
println "Parallel cell workers: ${objectThreadCount} of ${availableCpuThreads} available CPU threads"

def objectPool = Executors.newFixedThreadPool(objectThreadCount)
def futures = objectInfos.collect { info ->
    objectPool.submit({
        processObjectForExport(
                info,
                objectInfos,
                server,
                serverPath,
                mcherryChannelNum,
                egfpChannelNum,
                hasEgfpReporter,
                hasEgfpDclk1,
                imageName,
                constructGroup,
                dexGroup
        )
    } as Callable)
}
objectPool.shutdown()

int completed = 0
try {
    for (def future : futures) {
        def result = future.get()
        rows << result.row
        if (result.dapiPass as boolean)
            dapiPassCount++
        if (result.analysisEligible as boolean)
            grEligibleCount++
        else
            reviewOrExcludeCount++
        completed++
        if (completed % 10 == 0 || completed == objectInfos.size()) {
            double elapsedMinutes = (System.nanoTime() - runStartedNanos) / 60.0e9
            double roundedMinutes = Math.round(elapsedMinutes * 10.0) / 10.0
            println "Progress: ${completed}/${objectInfos.size()} objects (${roundedMinutes} min)"
        }
    }
} finally {
    if (!objectPool.awaitTermination(30, TimeUnit.SECONDS))
        objectPool.shutdownNow()
}

fireHierarchyUpdate()
println "Measurement complete. DAPI-QC pass: ${dapiPassCount}; GR-analysis eligible: ${grEligibleCount}; review/excluded/failed: ${reviewOrExcludeCount}"

def outDir = new File(exportFolderPath)
outDir.mkdirs()
String timestamp = new SimpleDateFormat("yyyyMMdd_HHmmss").format(new Date())
String safeName = imageName.replaceAll("[^a-zA-Z0-9._-]", "_")
def outFile = new File(outDir, safeName + "_step3_v8_3_GR_compartments_" + timestamp + ".csv")
exportRowsCsv(rows, outFile)
println "Exported CSV:"
println outFile.getAbsolutePath()

if (SAVE_IMAGE_DATA) {
    try {
        def entry = getProjectEntry()
        if (entry != null) {
            entry.saveImageData(imageData)
            println "Saved image data to project."
        }
    } catch (Throwable t) {
        println "Could not save image data: ${t.getMessage()}"
    }
}

println "========== Done: Step 3 v8.3 =========="

// ============================== MEASUREMENT =================================

def processObjectForExport(def info,
                           def objectInfos,
                           def server,
                           String serverPath,
                           int mcherryChannelNum,
                           int egfpChannelNum,
                           boolean hasEgfpReporter,
                           boolean hasEgfpDclk1,
                           String imageName,
                           String constructGroup,
                           String dexGroup) {
    def det = info.det
    def roi = info.roi
    try {
        def row = measureObjectV7(
                det,
                info,
                objectInfos,
                server,
                serverPath,
                roi,
                mcherryChannelNum,
                egfpChannelNum,
                hasEgfpReporter,
                hasEgfpDclk1
        )
        double dapiPass = safeDouble(row["Step3 v7 DAPI QC: pass"])
        double grPass = safeDouble(row["Step3 v7 GR expression QC: review pass"])
        double robustGrPass = safeDouble(row["Step3 v8.1 GR expression QC: robust pass"])
        double saturationPass = safeDouble(row["Step3 v8.2 GR saturation QC: pass"])
        double dclk1Pass = safeDouble(row["Step3 v7 DCLK1 expression QC: review pass"])
        double egfpReporterPass = safeDouble(row["Step3 v8.3 eGFP reporter expression QC: review pass"])
        boolean dualPositiveOrApplicable = !hasEgfpDclk1 || dclk1Pass == 1.0
        boolean legacyAnalysisEligible = dapiPass == 1.0 && grPass == 1.0 && dualPositiveOrApplicable
        boolean v81AnalysisEligible = dapiPass == 1.0 && robustGrPass == 1.0 && dualPositiveOrApplicable
        boolean analysisEligible = v81AnalysisEligible && saturationPass == 1.0
        String legacyEligibilityReason = ""
        if (dapiPass != 1.0)
            legacyEligibilityReason = "failed DAPI QC"
        else if (grPass != 1.0)
            legacyEligibilityReason = "low or uncertain mCherry-GR expression"
        else if (hasEgfpDclk1 && dclk1Pass != 1.0)
            legacyEligibilityReason = "low or uncertain eGFP-DCLK1 expression; not dual-positive"
        String eligibilityReason = legacyEligibilityReason
        if (dapiPass == 1.0 && grPass == 1.0 && robustGrPass != 1.0)
            eligibilityReason = "relative mCherry-GR signal burden below calibrated 0.10 cutoff"
        row["Step3 v8 analysis QC: eligible cell"] = legacyAnalysisEligible ? 1.0 : 0.0
        row["Step3 v8 analysis QC: eligibility reason"] = legacyEligibilityReason
        row["Step3 v8.1 analysis QC: eligible cell"] = v81AnalysisEligible ? 1.0 : 0.0
        row["Step3 v8.1 analysis QC: eligibility reason"] = eligibilityReason
        String v82EligibilityReason = eligibilityReason
        if (v81AnalysisEligible && saturationPass != 1.0)
            v82EligibilityReason = "mCherry-GR saturation exceeds 2% review limit"
        row["Step3 v8.2 analysis QC: eligible cell"] = analysisEligible ? 1.0 : 0.0
        row["Step3 v8.2 analysis QC: eligibility reason"] = v82EligibilityReason
        boolean reporterPositiveOrApplicable = !hasEgfpReporter || egfpReporterPass == 1.0
        boolean v83AnalysisEligible = analysisEligible && reporterPositiveOrApplicable
        String v83EligibilityReason = v82EligibilityReason
        if (analysisEligible && !reporterPositiveOrApplicable)
            v83EligibilityReason = "low or uncertain eGFP reporter expression; cotransfected cell not confirmed"
        row["Step3 v8.3 analysis QC: eligible cell"] = v83AnalysisEligible ? 1.0 : 0.0
        row["Step3 v8.3 analysis QC: eligibility reason"] = v83EligibilityReason
        det.getMeasurementList().put("Step3 v8 analysis QC: eligible cell", legacyAnalysisEligible ? 1.0 : 0.0)
        det.getMeasurementList().put("Step3 v8.1 analysis QC: eligible cell", v81AnalysisEligible ? 1.0 : 0.0)
        det.getMeasurementList().put("Step3 v8.2 analysis QC: eligible cell", analysisEligible ? 1.0 : 0.0)
        det.getMeasurementList().put("Step3 v8.3 analysis QC: eligible cell", v83AnalysisEligible ? 1.0 : 0.0)

        String status
        if (dapiPass != 1.0)
            status = "excluded: DAPI QC"
        else if (grPass != 1.0)
            status = "review: low or uncertain mCherry-GR expression"
        else if (robustGrPass != 1.0)
            status = "review: mCherry-GR below calibrated relative-burden cutoff"
        else if (!dualPositiveOrApplicable)
            status = "review: not dual-positive for tagged DCLK1 construct"
        else if (saturationPass != 1.0)
            status = "review: mCherry-GR saturation exceeds 2% limit"
        else if (!reporterPositiveOrApplicable)
            status = "review: eGFP reporter expression not confirmed"
        else
            status = hasEgfpReporter ? "measured: GR/eGFP cotransfection eligible" : "measured: GR-analysis eligible; no eGFP reporter"
        addBaseColumns(row, imageName, constructGroup, dexGroup, det, info.objectNo as int, roi, status)
        return [
                row: row,
                dapiPass: dapiPass == 1.0,
                analysisEligible: v83AnalysisEligible
        ]
    } catch (Throwable t) {
        println "WARNING: Object ${info.objectNo} failed: ${t.getMessage()}"
        return [
                row: makeNaNRow(
                        imageName,
                        constructGroup,
                        dexGroup,
                        det,
                        info.objectNo as int,
                        roi,
                        "measurement failed: ${t.getMessage()}"
                ),
                dapiPass: false,
                analysisEligible: false
        ]
    }
}

def measureObjectV7(def det,
                       def info,
                       def objectInfos,
                       def server,
                       String serverPath,
                       def dapiROI,
                       int mcherryChannelNum,
                       int egfpChannelNum,
                       boolean hasEgfpReporter,
                       boolean hasEgfpDclk1) {

    def strictNuclearROI = dapiROI
    def nuclearROI = safeBufferROI(dapiROI, NUCLEAR_EDGE_TOLERANCE_PX)
    if (!roiUsable(nuclearROI))
        nuclearROI = dapiROI

    def ringOuterROI = safeBufferROI(dapiROI, PERINUCLEAR_RING_OUTER_RADIUS_PX)
    if (!roiUsable(ringOuterROI))
        ringOuterROI = nuclearROI

    def outerROI = safeBufferROI(dapiROI, OUTER_SIGNAL_RADIUS_FROM_DAPI_PX)
    if (!roiUsable(outerROI))
        outerROI = nuclearROI

    def backgroundROI = safeBufferROI(dapiROI, BACKGROUND_RADIUS_FROM_DAPI_PX)
    if (!roiUsable(backgroundROI))
        backgroundROI = outerROI

    def nonNuclearOuterROI = safeSubtractROI(outerROI, nuclearROI)
    if (!roiUsable(nonNuclearOuterROI))
        nonNuclearOuterROI = outerROI

    def ringBandROI = safeSubtractROI(ringOuterROI, nuclearROI)
    if (!roiUsable(ringBandROI))
        ringBandROI = nonNuclearOuterROI

    def distalOuterROI = safeSubtractROI(outerROI, ringOuterROI)
    if (!roiUsable(distalOuterROI))
        distalOuterROI = nonNuclearOuterROI

    def backgroundAnnulusROI = safeSubtractROI(backgroundROI, outerROI)
    if (!roiUsable(backgroundAnnulusROI))
        backgroundAnnulusROI = backgroundROI

    def requestBox = makeRequestBox(backgroundROI, server)
    if (requestBox.w <= 0 || requestBox.h <= 0)
        return emptyMeasurementRow()

    def request = RegionRequest.createInstance(serverPath, DOWNSAMPLE, requestBox.x, requestBox.y, requestBox.w, requestBox.h)
    def pathImage = IJTools.convertToImagePlus(server, request)
    def imp = pathImage.getImage()

    float[] mcherryPixels = (float[]) imp.getStack().getProcessor(mcherryChannelNum).convertToFloatProcessor().getPixels()
    float[] egfpPixels = null
    if (hasEgfpReporter)
        egfpPixels = (float[]) imp.getStack().getProcessor(egfpChannelNum).convertToFloatProcessor().getPixels()

    byte[] dapiMask = createMask(pathImage, strictNuclearROI)
    byte[] strictNuclearMask = createMask(pathImage, strictNuclearROI)
    byte[] nuclearMask = createMask(pathImage, nuclearROI)
    byte[] outerMask = createMask(pathImage, nonNuclearOuterROI)
    byte[] ringMask = createMask(pathImage, ringBandROI)
    byte[] distalMask = createMask(pathImage, distalOuterROI)
    byte[] localMask = createMask(pathImage, backgroundROI)
    byte[] backgroundAnnulusMask = createMask(pathImage, backgroundAnnulusROI)
    byte[] analysisMask = createMask(pathImage, outerROI)

    double distanceToImageEdgePx = minimumDistanceToImageEdge(
            info.cx as double, info.cy as double, server.getWidth(), server.getHeight()
    )
    boolean outerRoiComplete = roiFullyInsideImage(outerROI, server)
    boolean backgroundRoiComplete = roiFullyInsideImage(backgroundROI, server)

    def dapiShape = calculateMaskShape(dapiMask, requestBox.w, requestBox.h, DOWNSAMPLE)
    double aspectRatio = safeAspectRatio(dapiROI)
    boolean dapiPass =
            !Double.isNaN(dapiShape.area as double) &&
            (dapiShape.area as double) >= MIN_DAPI_AREA_PX2 &&
            (dapiShape.area as double) <= MAX_DAPI_AREA_PX2 &&
            !Double.isNaN(dapiShape.circularity as double) &&
            (dapiShape.circularity as double) >= MIN_DAPI_CIRCULARITY &&
            !Double.isNaN(aspectRatio) &&
            aspectRatio <= MAX_DAPI_ASPECT_RATIO
    String dapiReason = dapiPass ? "" :
            buildDapiReason(dapiShape.area as double, dapiShape.circularity as double, aspectRatio)

    if (!dapiPass) {
        def rowExcluded = emptyMeasurementRow()
        addDapiQc(rowExcluded, dapiShape, aspectRatio, false, dapiReason)
        writeDapiQc(det.getMeasurementList(), dapiShape, aspectRatio, false)
        return rowExcluded
    }

    def ownershipCandidates = getOwnershipCandidates(
            info, objectInfos, outerROI, OWNERSHIP_MARGIN_PX
    )
    byte[] analysisOwnedMask = createOwnedMask(
            analysisMask, info, ownershipCandidates,
            requestBox.x, requestBox.y, requestBox.w, requestBox.h,
            DOWNSAMPLE, OWNERSHIP_MARGIN_PX
    )
    byte[] strictNuclearOwnedMask = createAndMask(strictNuclearMask, analysisOwnedMask)
    byte[] nuclearOwnedMask = createAndMask(nuclearMask, analysisOwnedMask)
    byte[] outerOwnedMask = createAndMask(outerMask, analysisOwnedMask)
    byte[] ringOwnedMask = createAndMask(ringMask, analysisOwnedMask)
    byte[] distalOwnedMask = createAndMask(distalMask, analysisOwnedMask)
    def backgroundOwnershipCandidates = getOwnershipCandidates(
            info, objectInfos, backgroundROI, OWNERSHIP_MARGIN_PX
    )
    byte[] backgroundAnnulusOwnedMask = createOwnedMask(
            backgroundAnnulusMask, info, backgroundOwnershipCandidates,
            requestBox.x, requestBox.y, requestBox.w, requestBox.h,
            DOWNSAMPLE, OWNERSHIP_MARGIN_PX
    )

    long backgroundAnnulusPixelCount = countMaskPixels(backgroundAnnulusMask)
    long ownedBackgroundAnnulusPixelCount = countMaskPixels(backgroundAnnulusOwnedMask)
    double ownedBackgroundAnnulusFraction = safeFraction(
            ownedBackgroundAnnulusPixelCount as double,
            backgroundAnnulusPixelCount as double
    )
    long analysisPixelCount = countMaskPixels(analysisMask)
    long ownedAnalysisPixelCount = countMaskPixels(analysisOwnedMask)
    double ownedAnalysisFraction = safeFraction(
            ownedAnalysisPixelCount as double,
            analysisPixelCount as double
    )

    double mcherryBackground = calculatePercentile(mcherryPixels, backgroundAnnulusMask, BACKGROUND_PERCENTILE)
    if (Double.isNaN(mcherryBackground))
        mcherryBackground = calculatePercentile(mcherryPixels, localMask, BACKGROUND_PERCENTILE)
    double mcherryHigh = calculatePercentile(mcherryPixels, analysisOwnedMask, SIGNAL_HIGH_PERCENTILE)
    if (Double.isNaN(mcherryBackground))
        mcherryBackground = 0.0
    double mcherryOwnedBackground = calculatePercentile(
            mcherryPixels, backgroundAnnulusOwnedMask, BACKGROUND_PERCENTILE
    )
    if (Double.isNaN(mcherryOwnedBackground))
        mcherryOwnedBackground = mcherryBackground
    if (Double.isNaN(mcherryHigh))
        mcherryHigh = mcherryBackground
    double mcherryThreshold = localPositiveThreshold(mcherryBackground, mcherryHigh)

    byte[] strictNuclearMcherryPositive = createPositiveMask(mcherryPixels, strictNuclearOwnedMask, mcherryThreshold)
    byte[] nuclearMcherryPositive = createPositiveMask(mcherryPixels, nuclearOwnedMask, mcherryThreshold)
    byte[] outerMcherryPositive = createPositiveMask(mcherryPixels, outerOwnedMask, mcherryThreshold)
    byte[] ringMcherryPositive = createPositiveMask(mcherryPixels, ringOwnedMask, mcherryThreshold)
    byte[] distalMcherryPositive = createPositiveMask(mcherryPixels, distalOwnedMask, mcherryThreshold)

    def strictNuclearMcherry = statsBgSub(mcherryPixels, strictNuclearMcherryPositive, DOWNSAMPLE, mcherryBackground)
    def nuclearMcherry = statsBgSub(mcherryPixels, nuclearMcherryPositive, DOWNSAMPLE, mcherryBackground)
    def outerMcherry = statsBgSub(mcherryPixels, outerMcherryPositive, DOWNSAMPLE, mcherryBackground)
    def ringMcherry = statsBgSub(mcherryPixels, ringMcherryPositive, DOWNSAMPLE, mcherryBackground)
    def distalMcherry = statsBgSub(mcherryPixels, distalMcherryPositive, DOWNSAMPLE, mcherryBackground)
    def strictNuclearAll = statsBgSub(mcherryPixels, strictNuclearOwnedMask, DOWNSAMPLE, mcherryBackground)
    def nuclearAll = statsBgSub(mcherryPixels, nuclearOwnedMask, DOWNSAMPLE, mcherryBackground)
    def outerAll = statsBgSub(mcherryPixels, outerOwnedMask, DOWNSAMPLE, mcherryBackground)
    def ringAll = statsBgSub(mcherryPixels, ringOwnedMask, DOWNSAMPLE, mcherryBackground)
    def distalAll = statsBgSub(mcherryPixels, distalOwnedMask, DOWNSAMPLE, mcherryBackground)
    def nuclearAllOwnedBackground = statsBgSub(
            mcherryPixels, nuclearOwnedMask, DOWNSAMPLE, mcherryOwnedBackground
    )
    def outerAllOwnedBackground = statsBgSub(
            mcherryPixels, outerOwnedMask, DOWNSAMPLE, mcherryOwnedBackground
    )

    double totalPositiveIntegrated = finiteZero(nuclearMcherry.integrated) + finiteZero(outerMcherry.integrated)
    double nuclearFraction = totalPositiveIntegrated > 0.0 ? finiteZero(nuclearMcherry.integrated) / totalPositiveIntegrated : Double.NaN
    double outerFraction = Double.isNaN(nuclearFraction) ? Double.NaN : 1.0 - nuclearFraction
    double strictNuclearFraction = safeFraction(finiteZero(strictNuclearMcherry.integrated), totalPositiveIntegrated)
    double edgeIntegrated = Math.max(finiteZero(nuclearMcherry.integrated) - finiteZero(strictNuclearMcherry.integrated), 0.0)
    double edgeFraction = safeFraction(edgeIntegrated, totalPositiveIntegrated)
    double ringFraction = safeFraction(finiteZero(ringMcherry.integrated), totalPositiveIntegrated)
    double distalFraction = safeFraction(finiteZero(distalMcherry.integrated), totalPositiveIntegrated)
    double nuclearPositiveAreaFraction = safeFraction(nuclearMcherry.count as double, nuclearAll.count as double)
    double outerPositiveAreaFraction = safeFraction(outerMcherry.count as double, outerAll.count as double)
    double nuclearToOuterMeanRatio = safeRatioWithPseudocount(nuclearMcherry.mean, outerMcherry.mean, 1.0)
    double log2NuclearToOuterMeanRatio = safeLog2Ratio(nuclearMcherry.mean, outerMcherry.mean, 1.0)
    double nuclearEnrichmentIndex = safeFraction(
            finiteZero(nuclearMcherry.mean) + 1.0,
            finiteZero(nuclearMcherry.mean) + finiteZero(outerMcherry.mean) + 2.0
    )

    // Sensitivity endpoints include every background-subtracted pixel and do
    // not use the localization-dependent local p99 positive-pixel cutoff.
    double totalAllSignalIntegrated = finiteZero(nuclearAll.integrated) + finiteZero(outerAll.integrated)
    double allSignalNuclearFraction = safeFraction(
            finiteZero(nuclearAll.integrated), totalAllSignalIntegrated
    )
    double totalAllSignalOwnedBackgroundIntegrated =
            finiteZero(nuclearAllOwnedBackground.integrated) +
                    finiteZero(outerAllOwnedBackground.integrated)
    double allSignalOwnedBackgroundNuclearFraction = safeFraction(
            finiteZero(nuclearAllOwnedBackground.integrated),
            totalAllSignalOwnedBackgroundIntegrated
    )

    double mcherrySaturationThreshold = inferSaturationThreshold(
            mcherryPixels, MCHERRY_SATURATION_ABSOLUTE_THRESHOLD
    )
    def saturatedNuclear = calculateSaturationStats(
            mcherryPixels, nuclearOwnedMask, mcherrySaturationThreshold
    )
    def saturatedOuter = calculateSaturationStats(
            mcherryPixels, outerOwnedMask, mcherrySaturationThreshold
    )
    def saturatedLocal = calculateSaturationStats(
            mcherryPixels, analysisOwnedMask, mcherrySaturationThreshold
    )
    boolean mcherrySaturationPass =
            fractionAtOrBelow(saturatedNuclear.fraction as double, MAX_MCHERRY_SATURATED_FRACTION) &&
                    fractionAtOrBelow(saturatedOuter.fraction as double, MAX_MCHERRY_SATURATED_FRACTION) &&
                    fractionAtOrBelow(saturatedLocal.fraction as double, MAX_MCHERRY_SATURATED_FRACTION)

    double totalAnalysisArea = finiteZero(nuclearAll.area) + finiteZero(outerAll.area)
    double totalPositiveArea = finiteZero(nuclearMcherry.area) + finiteZero(outerMcherry.area)
    double grPositiveAreaFraction = safeFraction(totalPositiveArea, totalAnalysisArea)
    double grSignalBurden = safeFraction(totalPositiveIntegrated, totalAnalysisArea)
    double grDynamicRange = mcherryHigh - mcherryBackground
    double grRelativeSignalBurden = safeFraction(grSignalBurden, grDynamicRange)
    boolean grExpressionPass =
            grDynamicRange >= MIN_EXPRESSION_DYNAMIC_RANGE &&
            (grPositiveAreaFraction >= MIN_EXPRESSION_POSITIVE_AREA_FRACTION ||
                    grSignalBurden >= MIN_EXPRESSION_SIGNAL_BURDEN)
    boolean robustGrExpressionPass =
            grExpressionPass && !Double.isNaN(grRelativeSignalBurden) &&
            grRelativeSignalBurden >= MIN_RELATIVE_GR_SIGNAL_BURDEN
    String grExpressionReason = buildExpressionReason(grDynamicRange, grPositiveAreaFraction, grSignalBurden, "mCherry-GR")

    double ringSignalBurden = safeFraction(finiteZero(ringMcherry.integrated), finiteZero(ringAll.area))
    double distalSignalBurden = safeFraction(finiteZero(distalMcherry.integrated), finiteZero(distalAll.area))
    double ringEnrichmentRatio = safeRatioWithPseudocount(ringSignalBurden, distalSignalBurden, 1.0)
    double ringAngularCoverage = calculateAngularCoverage(
            ringOwnedMask, ringMcherryPositive,
            requestBox.x, requestBox.y, requestBox.w, requestBox.h,
            DOWNSAMPLE, info.cx as double, info.cy as double,
            RING_ANGULAR_SECTORS,
            MIN_RING_POSITIVE_PIXELS_PER_SECTOR,
            MIN_RING_POSITIVE_FRACTION_PER_SECTOR
    )
    boolean ringCandidateReview =
            grExpressionPass &&
            !Double.isNaN(ringFraction) && ringFraction >= RING_REVIEW_MIN_TOTAL_GR_FRACTION &&
            !Double.isNaN(ringEnrichmentRatio) && ringEnrichmentRatio >= RING_REVIEW_MIN_ENRICHMENT_RATIO &&
            !Double.isNaN(ringAngularCoverage) && ringAngularCoverage >= RING_REVIEW_MIN_ANGULAR_COVERAGE

    boolean translocatedReview =
            grExpressionPass && !Double.isNaN(nuclearFraction) &&
            nuclearFraction >= TRANSLOCATED_NUCLEAR_FRACTION_REVIEW_CUTOFF
    boolean outerRetainedReview =
            grExpressionPass && !Double.isNaN(outerFraction) &&
            outerFraction >= OUTER_RETAINED_FRACTION_REVIEW_CUTOFF

    double egfpBackground = Double.NaN
    double egfpHigh = Double.NaN
    double egfpThreshold = Double.NaN
    def nuclearEgfp = emptyStats()
    def outerEgfp = emptyStats()
    def ringEgfp = emptyStats()
    def distalEgfp = emptyStats()
    def outerMcherryEgfp = emptyStats()
    def ringMcherryEgfp = emptyStats()
    def distalMcherryEgfp = emptyStats()
    double outerMcherryAreaEgfpOverlapFraction = Double.NaN
    double outerMcherryIntensityEgfpOverlapFraction = Double.NaN
    double dclk1AssociatedRetainedGrFraction = Double.NaN
    double egfpDynamicRange = Double.NaN
    double egfpOuterPositiveAreaFraction = Double.NaN
    double egfpOuterSignalBurden = Double.NaN
    double egfpPositiveAreaFraction = Double.NaN
    double egfpSignalBurden = Double.NaN
    boolean egfpExpressionPass = false
    String egfpExpressionReason = hasEgfpReporter ? "eGFP reporter not measurable" : "not applicable: no eGFP reporter channel"

    if (hasEgfpReporter && egfpPixels != null) {
        egfpBackground = calculatePercentile(egfpPixels, backgroundAnnulusMask, BACKGROUND_PERCENTILE)
        if (Double.isNaN(egfpBackground))
            egfpBackground = calculatePercentile(egfpPixels, localMask, BACKGROUND_PERCENTILE)
        egfpHigh = calculatePercentile(egfpPixels, analysisOwnedMask, SIGNAL_HIGH_PERCENTILE)
        if (Double.isNaN(egfpBackground))
            egfpBackground = 0.0
        if (Double.isNaN(egfpHigh))
            egfpHigh = egfpBackground
        egfpThreshold = localPositiveThreshold(egfpBackground, egfpHigh)

        byte[] nuclearEgfpPositive = createPositiveMask(egfpPixels, nuclearOwnedMask, egfpThreshold)
        byte[] outerEgfpPositive = createPositiveMask(egfpPixels, outerOwnedMask, egfpThreshold)
        byte[] ringEgfpPositive = createPositiveMask(egfpPixels, ringOwnedMask, egfpThreshold)
        byte[] distalEgfpPositive = createPositiveMask(egfpPixels, distalOwnedMask, egfpThreshold)
        byte[] outerMcherryAndEgfpPositive = createAndMask(outerMcherryPositive, outerEgfpPositive)
        byte[] ringMcherryAndEgfpPositive = createAndMask(ringMcherryPositive, ringEgfpPositive)
        byte[] distalMcherryAndEgfpPositive = createAndMask(distalMcherryPositive, distalEgfpPositive)

        nuclearEgfp = statsBgSub(egfpPixels, nuclearEgfpPositive, DOWNSAMPLE, egfpBackground)
        outerEgfp = statsBgSub(egfpPixels, outerEgfpPositive, DOWNSAMPLE, egfpBackground)
        ringEgfp = statsBgSub(egfpPixels, ringEgfpPositive, DOWNSAMPLE, egfpBackground)
        distalEgfp = statsBgSub(egfpPixels, distalEgfpPositive, DOWNSAMPLE, egfpBackground)
        outerMcherryEgfp = statsBgSub(mcherryPixels, outerMcherryAndEgfpPositive, DOWNSAMPLE, mcherryBackground)
        ringMcherryEgfp = statsBgSub(mcherryPixels, ringMcherryAndEgfpPositive, DOWNSAMPLE, mcherryBackground)
        distalMcherryEgfp = statsBgSub(mcherryPixels, distalMcherryAndEgfpPositive, DOWNSAMPLE, mcherryBackground)
        outerMcherryAreaEgfpOverlapFraction = safeFraction(outerMcherryEgfp.count as double, outerMcherry.count as double)
        outerMcherryIntensityEgfpOverlapFraction = safeFraction(
                finiteZero(outerMcherryEgfp.integrated),
                finiteZero(outerMcherry.integrated)
        )
        dclk1AssociatedRetainedGrFraction = safeFraction(
                finiteZero(ringMcherryEgfp.integrated) + finiteZero(distalMcherryEgfp.integrated),
                totalPositiveIntegrated
        )

        egfpDynamicRange = egfpHigh - egfpBackground
        double totalEgfpPositiveArea = finiteZero(nuclearEgfp.area) + finiteZero(outerEgfp.area)
        double totalEgfpIntegrated = finiteZero(nuclearEgfp.integrated) + finiteZero(outerEgfp.integrated)
        double totalEgfpAnalysisArea = finiteZero(nuclearAll.area) + finiteZero(outerAll.area)
        egfpOuterPositiveAreaFraction = safeFraction(finiteZero(outerEgfp.area), finiteZero(outerAll.area))
        egfpOuterSignalBurden = safeFraction(finiteZero(outerEgfp.integrated), finiteZero(outerAll.area))
        egfpPositiveAreaFraction = safeFraction(totalEgfpPositiveArea, totalEgfpAnalysisArea)
        egfpSignalBurden = safeFraction(totalEgfpIntegrated, totalEgfpAnalysisArea)
        egfpExpressionPass =
                egfpDynamicRange >= MIN_EXPRESSION_DYNAMIC_RANGE &&
                (egfpPositiveAreaFraction >= MIN_EXPRESSION_POSITIVE_AREA_FRACTION ||
                        egfpSignalBurden >= MIN_EXPRESSION_SIGNAL_BURDEN)
        egfpExpressionReason = buildExpressionReason(egfpDynamicRange, egfpPositiveAreaFraction, egfpSignalBurden, "eGFP reporter")
    }

    def ml = det.getMeasurementList()
    writeDapiQc(ml, dapiShape, aspectRatio, true)
    ml.put("Step3 v7 GR threshold: local background p10", mcherryBackground)
    ml.put("Step3 v7 GR threshold: local signal p99", mcherryHigh)
    ml.put("Step3 v7 GR threshold: dynamic range", grDynamicRange)
    ml.put("Step3 v7 GR threshold: positive pixel cutoff", mcherryThreshold)

    ml.put("Step3 v7 GR expression QC: positive area fraction", grPositiveAreaFraction)
    ml.put("Step3 v7 GR expression QC: signal burden", grSignalBurden)
    ml.put("Step3 v7 GR expression QC: review pass", grExpressionPass ? 1.0 : 0.0)
    ml.put("Step3 v8.1 GR expression QC: relative signal burden", grRelativeSignalBurden)
    ml.put("Step3 v8.1 GR expression QC: robust pass", robustGrExpressionPass ? 1.0 : 0.0)

    ml.put("Step3 v8.2 GR saturation QC: threshold", mcherrySaturationThreshold)
    ml.put("Step3 v8.2 GR saturation QC: nuclear saturated fraction", saturatedNuclear.fraction as double)
    ml.put("Step3 v8.2 GR saturation QC: outer saturated fraction", saturatedOuter.fraction as double)
    ml.put("Step3 v8.2 GR saturation QC: total local saturated fraction", saturatedLocal.fraction as double)
    ml.put("Step3 v8.2 GR saturation QC: pass", mcherrySaturationPass ? 1.0 : 0.0)

    ml.put("Step3 v8.2 geometry QC: distance to nearest image edge px", distanceToImageEdgePx)
    ml.put("Step3 v8.2 geometry QC: outer ROI complete", outerRoiComplete ? 1.0 : 0.0)
    ml.put("Step3 v8.2 geometry QC: background ROI complete", backgroundRoiComplete ? 1.0 : 0.0)
    ml.put("Step3 v8.2 geometry QC: owned analysis area fraction", ownedAnalysisFraction)
    ml.put("Step3 v8.2 geometry QC: owned background annulus fraction", ownedBackgroundAnnulusFraction)
    ml.put("Step3 v8.2 GR threshold: ownership-clipped background p10", mcherryOwnedBackground)

    ml.put("Step3 v7 geometry: strict DAPI area px^2", strictNuclearAll.area)
    ml.put("Step3 v7 geometry: edge-tolerant nuclear area px^2", nuclearAll.area)
    ml.put("Step3 v7 geometry: perinuclear ring-band area px^2", ringAll.area)
    ml.put("Step3 v7 geometry: distal cytosolic area px^2", distalAll.area)
    ml.put("Step3 v7 geometry: total outer area px^2", outerAll.area)

    ml.put("Step3 v7 GR signal: strict DAPI-overlap integrated", strictNuclearMcherry.integrated)
    ml.put("Step3 v7 GR signal: edge-tolerant nuclear integrated", nuclearMcherry.integrated)
    ml.put("Step3 v7 GR signal: boundary uncertainty integrated", edgeIntegrated)
    ml.put("Step3 v7 GR signal: perinuclear ring-band integrated", ringMcherry.integrated)
    ml.put("Step3 v7 GR signal: distal cytosolic integrated", distalMcherry.integrated)
    ml.put("Step3 v7 GR signal: total outer integrated", outerMcherry.integrated)
    ml.put("Step3 v7 GR signal: total local GR-positive integrated", totalPositiveIntegrated)
    ml.put("Step3 v7 GR signal: edge-tolerant nuclear positive area fraction", nuclearPositiveAreaFraction)
    ml.put("Step3 v7 GR signal: total outer positive area fraction", outerPositiveAreaFraction)

    ml.put("Step3 v7 GR translocation: strict DAPI-overlap nuclear fraction", strictNuclearFraction)
    ml.put("Step3 v7 GR translocation: edge-tolerant nuclear fraction", nuclearFraction)
    ml.put("Step3 v7 GR translocation: boundary uncertainty fraction", edgeFraction)
    ml.put("Step3 v7 GR retention: total non-nuclear fraction", outerFraction)
    ml.put("Step3 v7 GR retention: perinuclear ring-band fraction", ringFraction)
    ml.put("Step3 v7 GR retention: distal cytosolic fraction", distalFraction)
    ml.put("Step3 v7 GR translocation: nuclear/outer positive mean ratio", nuclearToOuterMeanRatio)
    ml.put("Step3 v7 GR translocation: log2 nuclear/outer positive mean ratio", log2NuclearToOuterMeanRatio)
    ml.put("Step3 v8 GR translocation: nuclear enrichment index", nuclearEnrichmentIndex)
    ml.put("Step3 v8.2 GR translocation sensitivity: all-signal nuclear fraction", allSignalNuclearFraction)
    ml.put("Step3 v8.2 GR translocation sensitivity: ownership-background all-signal nuclear fraction",
            allSignalOwnedBackgroundNuclearFraction)
    ml.put("Step3 v8.2 GR signal sensitivity: all-signal nuclear integrated", nuclearAll.integrated)
    ml.put("Step3 v8.2 GR signal sensitivity: all-signal outer integrated", outerAll.integrated)
    ml.put("Step3 v8.2 GR signal sensitivity: all-signal total local integrated", totalAllSignalIntegrated)
    ml.put("Step3 v7 GR translocation: translocated review flag", translocatedReview ? 1.0 : 0.0)
    ml.put("Step3 v7 GR retention: outer-retained review flag", outerRetainedReview ? 1.0 : 0.0)

    ml.put("Step3 v7 GR ring: perinuclear signal burden", ringSignalBurden)
    ml.put("Step3 v7 GR ring: distal signal burden", distalSignalBurden)
    ml.put("Step3 v7 GR ring: perinuclear/distal enrichment ratio", ringEnrichmentRatio)
    ml.put("Step3 v7 GR ring: angular coverage fraction", ringAngularCoverage)
    ml.put("Step3 v7 GR ring: candidate review flag", ringCandidateReview ? 1.0 : 0.0)

    // Construct-neutral reporter QC supports both eGFP-DCLK1 and the eGFP
    // empty-vector control. Existing DCLK1-specific columns remain DCLK1-only.
    ml.put("Step3 v8.3 eGFP reporter threshold: local background p10", egfpBackground)
    ml.put("Step3 v8.3 eGFP reporter threshold: local signal p99", egfpHigh)
    ml.put("Step3 v8.3 eGFP reporter threshold: dynamic range", egfpDynamicRange)
    ml.put("Step3 v8.3 eGFP reporter threshold: positive pixel cutoff", egfpThreshold)
    ml.put("Step3 v8.3 eGFP reporter expression QC: total local positive area fraction", egfpPositiveAreaFraction)
    ml.put("Step3 v8.3 eGFP reporter expression QC: total local signal burden", egfpSignalBurden)
    ml.put("Step3 v8.3 eGFP reporter expression QC: review pass", hasEgfpReporter ? (egfpExpressionPass ? 1.0 : 0.0) : Double.NaN)

    ml.put("Step3 v7 DCLK1 threshold: local background p10", hasEgfpDclk1 ? egfpBackground : Double.NaN)
    ml.put("Step3 v7 DCLK1 threshold: local signal p99", hasEgfpDclk1 ? egfpHigh : Double.NaN)
    ml.put("Step3 v7 DCLK1 threshold: dynamic range", hasEgfpDclk1 ? egfpDynamicRange : Double.NaN)
    ml.put("Step3 v7 DCLK1 threshold: positive pixel cutoff", hasEgfpDclk1 ? egfpThreshold : Double.NaN)
    ml.put("Step3 v7 DCLK1 expression QC: outer positive area fraction", hasEgfpDclk1 ? egfpOuterPositiveAreaFraction : Double.NaN)
    ml.put("Step3 v7 DCLK1 expression QC: outer signal burden", hasEgfpDclk1 ? egfpOuterSignalBurden : Double.NaN)
    ml.put("Step3 v8 DCLK1 expression QC: total local positive area fraction", hasEgfpDclk1 ? egfpPositiveAreaFraction : Double.NaN)
    ml.put("Step3 v8 DCLK1 expression QC: total local signal burden", hasEgfpDclk1 ? egfpSignalBurden : Double.NaN)
    ml.put("Step3 v7 DCLK1 expression QC: review pass", hasEgfpDclk1 ? (egfpExpressionPass ? 1.0 : 0.0) : Double.NaN)
    ml.put("Step3 v8 DCLK1 signal: nuclear eGFP-positive integrated", hasEgfpDclk1 ? nuclearEgfp.integrated : Double.NaN)
    ml.put("Step3 v8 DCLK1 signal: total local eGFP-positive integrated",
            hasEgfpDclk1 ? finiteZero(nuclearEgfp.integrated) + finiteZero(outerEgfp.integrated) : Double.NaN)
    ml.put("Step3 v7 DCLK1 signal: perinuclear eGFP-positive integrated", hasEgfpDclk1 ? ringEgfp.integrated : Double.NaN)
    ml.put("Step3 v7 DCLK1 signal: distal eGFP-positive integrated", hasEgfpDclk1 ? distalEgfp.integrated : Double.NaN)
    ml.put("Step3 v7 DCLK1 signal: total outer eGFP-positive integrated", hasEgfpDclk1 ? outerEgfp.integrated : Double.NaN)

    ml.put("Step3 v7 DCLK1-GR overlap: retained GR area overlapping eGFP fraction", hasEgfpDclk1 ? outerMcherryAreaEgfpOverlapFraction : Double.NaN)
    ml.put("Step3 v7 DCLK1-GR overlap: retained GR intensity overlapping eGFP fraction", hasEgfpDclk1 ? outerMcherryIntensityEgfpOverlapFraction : Double.NaN)
    ml.put("Step3 v7 DCLK1-GR overlap: retained GR overlapping eGFP integrated", hasEgfpDclk1 ? outerMcherryEgfp.integrated : Double.NaN)
    ml.put("Step3 v7 DCLK1-GR combined: DCLK1-associated retained GR fraction of total GR", hasEgfpDclk1 ? dclk1AssociatedRetainedGrFraction : Double.NaN)

    def row = emptyMeasurementRow()
    getMeasurementNamesForExport().each { m -> row[m] = ml.get(m) }
    row["Step3 v7 DAPI QC: exclusion reason"] = dapiReason
    row["Step3 v7 GR expression QC: review reason"] = grExpressionReason
    row["Step3 v8.3 eGFP reporter expression QC: review reason"] = egfpExpressionReason
    row["Step3 v7 DCLK1 expression QC: review reason"] = hasEgfpDclk1 ? egfpExpressionReason : "not applicable: eGFP reporter is not DCLK1"
    return row
}

// ============================== HELPERS =====================================

def getNucleusOrObjectROI(def obj) {
    if (obj == null)
        return null
    try {
        if (obj instanceof PathCellObject) {
            def nucleusROI = obj.getNucleusROI()
            if (nucleusROI != null)
                return nucleusROI
        }
    } catch (Throwable ignored) {}
    try {
        return obj.getROI()
    } catch (Throwable ignored) {
        return null
    }
}

def getChannelNames(def server) {
    try {
        def channels = server.getMetadata().getChannels().collect { it.getName() }
        if (channels != null && !channels.isEmpty())
            return channels
    } catch (Throwable ignored) {}
    int n = server.nChannels()
    return (1..n).collect { "Channel ${it}" }
}

String inferConstructGroup(String name, int nChannels) {
    String lower = name.toLowerCase()
    if (lower.contains("egfp") && lower.contains("backbone"))
        return "mCherry-GR + eGFP backbone"
    if (lower.contains("dcxt270"))
        return "mCherry-GR + DCLK1-DCXT270"
    if (lower.contains("s433") || lower.contains("s466"))
        return "mCherry-GR + eGFP-DCLK1-S433"
    if (lower.contains("dclk1-dcx") || lower.contains("dclk1_dcx") || lower.contains("dclk1-dcx"))
        return "mCherry-GR + eGFP-DCLK1-DCX"
    if (lower.contains("dclk1-l") || lower.contains("dclk1_l") || lower.contains("dclk1l"))
        return "mCherry-GR + eGFP-DCLK1-L"
    if (lower.contains("dclk1"))
        return "mCherry-GR + eGFP-DCLK1"
    if (nChannels == 2)
        return "mCherry-GR only"
    return "unknown"
}

String inferExperimentFolder(String serverPath, String imageName) {
    String text = "${serverPath ?: ""} ${imageName ?: ""}"
    def matcher = text =~ /(?:^|[\/\\\\])([0-9]{8})(?=[\/\\\\])/
    if (matcher.find())
        return matcher.group(1)
    return "undated"
}

String inferExportRootPath(String serverPath, String imageName) {
    String text = "${serverPath ?: ""} ${imageName ?: ""}"
    text = text.replace("\\", "/")
    text = text.replace("file://", "").replace("file:", "")
    // QuPath may expose local file paths as URLs (for example, spaces become
    // "%20"). Protect literal plus signs used in condition names while
    // decoding percent-escaped path characters.
    text = URLDecoder.decode(text.replace("+", "%2B"), "UTF-8")

    int volumesIndex = text.indexOf("/Volumes/")
    if (volumesIndex >= 0) {
        text = text.substring(volumesIndex)
    } else {
        int driveIndex = text.indexOf(":/")
        if (driveIndex > 0) {
            int start = driveIndex - 1
            text = text.substring(start)
        }
    }

    def matcher = text =~ /^(.*?)[\/\\]([0-9]{8})(?=[\/\\])/
    if (matcher.find())
        return new File(matcher.group(1), EXPORT_FOLDER_NAME).getAbsolutePath()

    return new File(System.getProperty("user.home"), EXPORT_FOLDER_NAME).getAbsolutePath()
}

String inferDexCondition(String name) {
    String lower = name.toLowerCase()
    if (lower.contains("+dex") || lower.contains("plusdex") || lower.contains("plus_dex") || lower.contains("__dex"))
        return "+DEX"
    if (lower.contains("-dex") || lower.contains("minusdex") || lower.contains("minus_dex") || lower.contains("_minus_dex"))
        return "-DEX"
    return "unknown"
}

def safeBufferROI(def roi, double distancePx) {
    try {
        return RoiTools.buffer(roi, distancePx)
    } catch (Throwable t) {
        println "WARNING: buffer failed (${distancePx} px): ${t.getMessage()}"
        return null
    }
}

def safeSubtractROI(def outer, def inner) {
    if (outer == null)
        return null
    if (inner == null)
        return outer
    try {
        return RoiTools.combineROIs(outer, inner, CombineOp.SUBTRACT)
    } catch (Throwable t) {
        println "WARNING: ROI subtraction failed: ${t.getMessage()}"
        return outer
    }
}

boolean roiUsable(def roi) {
    if (roi == null)
        return false
    try {
        return roi.getBoundsWidth() > 0 && roi.getBoundsHeight() > 0
    } catch (Throwable ignored) {
        return false
    }
}

boolean roiFullyInsideImage(def roi, def server) {
    if (!roiUsable(roi) || server == null)
        return false
    try {
        double x0 = roi.getBoundsX()
        double y0 = roi.getBoundsY()
        double x1 = x0 + roi.getBoundsWidth()
        double y1 = y0 + roi.getBoundsHeight()
        return x0 >= 0.0 && y0 >= 0.0 &&
                x1 <= server.getWidth() && y1 <= server.getHeight()
    } catch (Throwable ignored) {
        return false
    }
}

double minimumDistanceToImageEdge(double x, double y, int width, int height) {
    return Math.max(0.0, Math.min(Math.min(x, y), Math.min(width - x, height - y)))
}

def makeRequestBox(def roi, def server) {
    int x = Math.max(0, Math.floor(roi.getBoundsX() - REQUEST_MARGIN_PX).intValue())
    int y = Math.max(0, Math.floor(roi.getBoundsY() - REQUEST_MARGIN_PX).intValue())
    int w = Math.ceil(roi.getBoundsWidth() + 2.0 * REQUEST_MARGIN_PX).intValue()
    int h = Math.ceil(roi.getBoundsHeight() + 2.0 * REQUEST_MARGIN_PX).intValue()
    if (x + w > server.getWidth())
        w = server.getWidth() - x
    if (y + h > server.getHeight())
        h = server.getHeight() - y
    return [x: x, y: y, w: w, h: h]
}

byte[] createMask(def pathImage, def roi) {
    int w = pathImage.getImage().getWidth()
    int h = pathImage.getImage().getHeight()
    def mask = new ByteProcessor(w, h)
    if (roi == null)
        return (byte[]) mask.getPixels()
    try {
        mask.setValue(255.0)
        def ijRoi = IJTools.convertToIJRoi(roi, pathImage)
        if (ijRoi != null)
            mask.fill(ijRoi)
    } catch (Throwable t) {
        println "WARNING: Could not rasterize ROI: ${t.getMessage()}"
    }
    return (byte[]) mask.getPixels()
}

def getOwnershipCandidates(def info,
                           def objectInfos,
                           def analysisROI,
                           double marginPx) {
    double cx = info.cx as double
    double cy = info.cy as double
    double x0 = analysisROI.getBoundsX()
    double y0 = analysisROI.getBoundsY()
    double x1 = x0 + analysisROI.getBoundsWidth()
    double y1 = y0 + analysisROI.getBoundsHeight()
    double maxDx = Math.max(Math.abs(x0 - cx), Math.abs(x1 - cx))
    double maxDy = Math.max(Math.abs(y0 - cy), Math.abs(y1 - cy))
    double maxCurrentDistance = Math.sqrt(maxDx * maxDx + maxDy * maxDy)
    double candidateRadius = 2.0 * maxCurrentDistance + Math.max(marginPx, 0.0)
    double candidateRadiusSquared = candidateRadius * candidateRadius
    return objectInfos.findAll { other ->
        other == info || other.det == info.det ||
                squaredDistance(cx, cy, other.cx as double, other.cy as double) <= candidateRadiusSquared
    }
}

byte[] createOwnedMask(byte[] baseMask,
                       def info,
                       def objectInfos,
                       int requestX,
                       int requestY,
                       int width,
                       int height,
                       double downsample,
                       double ownershipMarginPx) {
    byte[] out = new byte[baseMask.length]
    for (int i = 0; i < baseMask.length; i++) {
        if (baseMask[i] == 0)
            continue
        int px = i % width
        int py = (int)Math.floor(i / (double)width)
        double wx = requestX + (px + 0.5) * downsample
        double wy = requestY + (py + 0.5) * downsample
        out[i] = ownedByThisObject(wx, wy, info, objectInfos, ownershipMarginPx) ? (byte)255 : (byte)0
    }
    return out
}

byte[] createPositiveMask(float[] pixels,
                          byte[] baseMask,
                          double threshold) {
    byte[] out = new byte[baseMask.length]
    for (int i = 0; i < baseMask.length; i++) {
        if (baseMask[i] != 0 && pixels[i] >= threshold)
            out[i] = (byte)255
    }
    return out
}

boolean ownedByThisObject(double x, double y, def info, def objectInfos, double marginPx) {
    double current = squaredDistance(x, y, info.cx as double, info.cy as double)
    for (def other : objectInfos) {
        if (other == info || other.det == info.det)
            continue
        double otherDist = squaredDistance(x, y, other.cx as double, other.cy as double)
        if (otherDist + marginPx * marginPx < current)
            return false
    }
    return true
}

double squaredDistance(double x1, double y1, double x2, double y2) {
    double dx = x1 - x2
    double dy = y1 - y2
    return dx * dx + dy * dy
}

byte[] createAndMask(byte[] a, byte[] b) {
    byte[] out = new byte[a.length]
    for (int i = 0; i < a.length; i++)
        out[i] = (a[i] != 0 && b[i] != 0) ? (byte)255 : (byte)0
    return out
}

long countMaskPixels(byte[] mask) {
    if (mask == null)
        return 0L
    long count = 0L
    for (byte value : mask) {
        if (value != 0)
            count++
    }
    return count
}

double calculateAngularCoverage(byte[] availableMask,
                                byte[] positiveMask,
                                int requestX,
                                int requestY,
                                int width,
                                int height,
                                double downsample,
                                double centerX,
                                double centerY,
                                int sectors,
                                int minPositivePixels,
                                double minPositiveFraction) {
    if (sectors <= 0 || availableMask == null || positiveMask == null)
        return Double.NaN
    int[] available = new int[sectors]
    int[] positive = new int[sectors]
    for (int i = 0; i < availableMask.length; i++) {
        if (availableMask[i] == 0)
            continue
        int px = i % width
        int py = (int)Math.floor(i / (double)width)
        double wx = requestX + (px + 0.5) * downsample
        double wy = requestY + (py + 0.5) * downsample
        double angle = Math.atan2(wy - centerY, wx - centerX)
        double normalized = (angle + Math.PI) / (2.0 * Math.PI)
        int sector = Math.floor(normalized * sectors).intValue()
        sector = Math.max(0, Math.min(sectors - 1, sector))
        available[sector]++
        if (positiveMask[i] != 0)
            positive[sector]++
    }
    int availableSectors = 0
    int positiveSectors = 0
    for (int s = 0; s < sectors; s++) {
        if (available[s] <= 0)
            continue
        availableSectors++
        int required = Math.max(minPositivePixels, Math.ceil(available[s] * minPositiveFraction).intValue())
        if (positive[s] >= required)
            positiveSectors++
    }
    return availableSectors > 0 ? positiveSectors / (double)availableSectors : Double.NaN
}

double calculatePercentile(float[] pixels, byte[] mask, double percentile) {
    def values = new ArrayList<Double>()
    for (int i = 0; i < pixels.length; i++) {
        if (mask[i] != 0)
            values.add((double)pixels[i])
    }
    if (values.isEmpty())
        return Double.NaN
    Collections.sort(values)
    double p = Math.max(0.0, Math.min(100.0, percentile)) / 100.0
    int idx = Math.round(p * (values.size() - 1)).intValue()
    idx = Math.max(0, Math.min(values.size() - 1, idx))
    return values.get(idx)
}

double localPositiveThreshold(double background, double highSignal) {
    double dynamicPart = Math.max(MIN_POSITIVE_ABOVE_BACKGROUND, (highSignal - background) * POSITIVE_DYNAMIC_RANGE_FRACTION)
    return background + dynamicPart
}

def statsBgSub(float[] pixels, byte[] mask, double downsample, double background) {
    long count = 0L
    double sum = 0.0
    double sumSq = 0.0
    double maxVal = Double.NEGATIVE_INFINITY
    for (int i = 0; i < pixels.length; i++) {
        if (mask[i] == 0)
            continue
        double v = Math.max((double)pixels[i] - background, 0.0)
        count++
        sum += v
        sumSq += v * v
        if (v > maxVal)
            maxVal = v
    }
    if (count == 0L)
        return emptyStats()
    double mean = sum / count
    double variance = Math.max((sumSq / count) - mean * mean, 0.0)
    double area = count * downsample * downsample
    return [
            count: count,
            area: area,
            mean: mean,
            integrated: sum * downsample * downsample,
            max: maxVal,
            sd: Math.sqrt(variance)
    ]
}

def calculateSaturationStats(float[] pixels, byte[] mask, double threshold) {
    long count = 0L
    long saturated = 0L
    for (int i = 0; i < pixels.length; i++) {
        if (mask[i] == 0)
            continue
        count++
        if (pixels[i] >= threshold)
            saturated++
    }
    if (count == 0L)
        return [count: 0L, saturatedCount: 0L, fraction: Double.NaN]
    return [count: count, saturatedCount: saturated, fraction: saturated / (double)count]
}

double inferSaturationThreshold(float[] pixels, double userThreshold) {
    if (userThreshold > 0.0)
        return userThreshold
    double maxVal = Double.NEGATIVE_INFINITY
    for (float value : pixels) {
        if (value > maxVal)
            maxVal = value
    }
    if (maxVal <= 255.0)
        return 250.0
    if (maxVal <= 4095.0)
        return 4000.0
    return 64000.0
}

boolean fractionAtOrBelow(double value, double limit) {
    return !Double.isNaN(value) && !Double.isInfinite(value) && value <= limit
}

def emptyStats() {
    return [count: 0L, area: 0.0, mean: Double.NaN, integrated: Double.NaN, max: Double.NaN, sd: Double.NaN]
}

double finiteZero(def value) {
    double v = safeDouble(value)
    if (Double.isNaN(v) || Double.isInfinite(v))
        return 0.0
    return v
}

double safeDouble(def value) {
    if (value == null)
        return Double.NaN
    try {
        return value as double
    } catch (Throwable ignored) {
        return Double.NaN
    }
}

def calculateMaskShape(byte[] mask, int width, int height, double downsample) {
    long count = 0L
    long boundary = 0L
    for (int y = 0; y < height; y++) {
        for (int x = 0; x < width; x++) {
            int idx = y * width + x
            if (mask[idx] == 0)
                continue
            count++
            boolean edge = x == 0 || y == 0 || x == width - 1 || y == height - 1
            if (!edge)
                edge = mask[idx - 1] == 0 || mask[idx + 1] == 0 || mask[idx - width] == 0 || mask[idx + width] == 0
            if (edge)
                boundary++
        }
    }
    if (count == 0L)
        return [area: Double.NaN, perimeter: Double.NaN, circularity: Double.NaN]
    double area = count * downsample * downsample
    double perimeter = Math.max(boundary * downsample, downsample)
    double circularity = Math.min(1.0, 4.0 * Math.PI * area / (perimeter * perimeter))
    return [area: area, perimeter: perimeter, circularity: circularity]
}

double safeAspectRatio(def roi) {
    try {
        double w = roi.getBoundsWidth()
        double h = roi.getBoundsHeight()
        if (w <= 0.0 || h <= 0.0)
            return Double.NaN
        return Math.max(w, h) / Math.min(w, h)
    } catch (Throwable ignored) {
        return Double.NaN
    }
}

String buildDapiReason(double area, double circularity, double aspectRatio) {
    def reasons = []
    if (Double.isNaN(area) || area < MIN_DAPI_AREA_PX2)
        reasons << "DAPI area too small"
    if (!Double.isNaN(area) && area > MAX_DAPI_AREA_PX2)
        reasons << "DAPI area too large"
    if (Double.isNaN(circularity) || circularity < MIN_DAPI_CIRCULARITY)
        reasons << "low DAPI circularity; possible stacked/merged nucleus"
    if (Double.isNaN(aspectRatio) || aspectRatio > MAX_DAPI_ASPECT_RATIO)
        reasons << "high DAPI aspect ratio; possible merged nucleus"
    return reasons.join("; ")
}

String buildExpressionReason(double dynamicRange,
                             double positiveAreaFraction,
                             double signalBurden,
                             String signalName) {
    def reasons = []
    if (Double.isNaN(dynamicRange) || dynamicRange < MIN_EXPRESSION_DYNAMIC_RANGE)
        reasons << "${signalName} dynamic range below review threshold"
    boolean broadEnough = !Double.isNaN(positiveAreaFraction) &&
            positiveAreaFraction >= MIN_EXPRESSION_POSITIVE_AREA_FRACTION
    boolean strongEnough = !Double.isNaN(signalBurden) &&
            signalBurden >= MIN_EXPRESSION_SIGNAL_BURDEN
    if (!broadEnough && !strongEnough)
        reasons << "${signalName} signal is too sparse and too weak for confident expression"
    return reasons.join("; ")
}

void addDapiQc(def row, def shape, double aspectRatio, boolean pass, String reason) {
    row["Step3 v7 DAPI QC: area px^2"] = shape.area
    row["Step3 v7 DAPI QC: perimeter px"] = shape.perimeter
    row["Step3 v7 DAPI QC: circularity"] = shape.circularity
    row["Step3 v7 DAPI QC: aspect ratio"] = aspectRatio
    row["Step3 v7 DAPI QC: pass"] = pass ? 1.0 : 0.0
    row["Step3 v7 DAPI QC: exclusion reason"] = reason
}

void writeDapiQc(def ml, def shape, double aspectRatio, boolean pass) {
    ml.put("Step3 v7 DAPI QC: area px^2", shape.area as double)
    ml.put("Step3 v7 DAPI QC: perimeter px", shape.perimeter as double)
    ml.put("Step3 v7 DAPI QC: circularity", shape.circularity as double)
    ml.put("Step3 v7 DAPI QC: aspect ratio", aspectRatio)
    ml.put("Step3 v7 DAPI QC: pass", pass ? 1.0 : 0.0)
}

double safeFraction(double numerator, double denominator) {
    if (Double.isNaN(numerator) || Double.isNaN(denominator) || denominator <= 0.0)
        return Double.NaN
    return numerator / denominator
}

double safeRatioWithPseudocount(double numerator, double denominator, double pseudocount) {
    if (Double.isNaN(numerator) || Double.isNaN(denominator))
        return Double.NaN
    return (numerator + pseudocount) / (denominator + pseudocount)
}

double safeLog2Ratio(double numerator, double denominator, double pseudocount) {
    double ratio = safeRatioWithPseudocount(numerator, denominator, pseudocount)
    if (Double.isNaN(ratio) || ratio <= 0.0)
        return Double.NaN
    return Math.log(ratio) / Math.log(2.0)
}

def emptyMeasurementRow() {
    def row = new LinkedHashMap<String, Object>()
    getMeasurementNamesForExport().each { row[it] = Double.NaN }
    return row
}

void addBaseColumns(def row,
                    String imageName,
                    String constructGroup,
                    String dexGroup,
                    def det,
                    int objectNo,
                    def roi,
                    String status) {
    def base = new LinkedHashMap<String, Object>()
    base["Image"] = imageName
    base["Construct_group_from_name"] = constructGroup
    base["DEX_condition_from_name"] = dexGroup
    base["Object_No"] = objectNo
    base["Object_ID"] = det.getID()?.toString() ?: objectNo.toString()
    base["Object_name"] = det.getName() ?: ""
    base["Centroid_X_px"] = roi == null ? Double.NaN : roi.getCentroidX()
    base["Centroid_Y_px"] = roi == null ? Double.NaN : roi.getCentroidY()
    base["Measurement_status"] = status

    def copy = new LinkedHashMap<String, Object>()
    copy.putAll(base)
    copy.putAll(row)
    row.clear()
    row.putAll(copy)
}

def makeNaNRow(String imageName,
               String constructGroup,
               String dexGroup,
               def det,
               int objectNo,
               def roi,
               String status) {
    def row = emptyMeasurementRow()
    addBaseColumns(row, imageName, constructGroup, dexGroup, det, objectNo, roi, status)
    return row
}

List<String> getMeasurementNamesForExport() {
    return [
            "Step3 v7 DAPI QC: area px^2",
            "Step3 v7 DAPI QC: perimeter px",
            "Step3 v7 DAPI QC: circularity",
            "Step3 v7 DAPI QC: aspect ratio",
            "Step3 v7 DAPI QC: pass",
            "Step3 v7 DAPI QC: exclusion reason",
            "Step3 v7 GR threshold: local background p10",
            "Step3 v7 GR threshold: local signal p99",
            "Step3 v7 GR threshold: dynamic range",
            "Step3 v7 GR threshold: positive pixel cutoff",
            "Step3 v7 GR expression QC: positive area fraction",
            "Step3 v7 GR expression QC: signal burden",
            "Step3 v7 GR expression QC: review pass",
            "Step3 v7 GR expression QC: review reason",
            "Step3 v8.1 GR expression QC: relative signal burden",
            "Step3 v8.1 GR expression QC: robust pass",
            "Step3 v8.2 GR saturation QC: threshold",
            "Step3 v8.2 GR saturation QC: nuclear saturated fraction",
            "Step3 v8.2 GR saturation QC: outer saturated fraction",
            "Step3 v8.2 GR saturation QC: total local saturated fraction",
            "Step3 v8.2 GR saturation QC: pass",
            "Step3 v8.2 geometry QC: distance to nearest image edge px",
            "Step3 v8.2 geometry QC: outer ROI complete",
            "Step3 v8.2 geometry QC: background ROI complete",
            "Step3 v8.2 geometry QC: owned analysis area fraction",
            "Step3 v8.2 geometry QC: owned background annulus fraction",
            "Step3 v8.2 GR threshold: ownership-clipped background p10",
            "Step3 v7 geometry: strict DAPI area px^2",
            "Step3 v7 geometry: edge-tolerant nuclear area px^2",
            "Step3 v7 geometry: perinuclear ring-band area px^2",
            "Step3 v7 geometry: distal cytosolic area px^2",
            "Step3 v7 geometry: total outer area px^2",
            "Step3 v7 GR signal: strict DAPI-overlap integrated",
            "Step3 v7 GR signal: edge-tolerant nuclear integrated",
            "Step3 v7 GR signal: boundary uncertainty integrated",
            "Step3 v7 GR signal: perinuclear ring-band integrated",
            "Step3 v7 GR signal: distal cytosolic integrated",
            "Step3 v7 GR signal: total outer integrated",
            "Step3 v7 GR signal: total local GR-positive integrated",
            "Step3 v7 GR signal: edge-tolerant nuclear positive area fraction",
            "Step3 v7 GR signal: total outer positive area fraction",
            "Step3 v7 GR translocation: strict DAPI-overlap nuclear fraction",
            "Step3 v7 GR translocation: edge-tolerant nuclear fraction",
            "Step3 v7 GR translocation: boundary uncertainty fraction",
            "Step3 v7 GR retention: total non-nuclear fraction",
            "Step3 v7 GR retention: perinuclear ring-band fraction",
            "Step3 v7 GR retention: distal cytosolic fraction",
            "Step3 v7 GR translocation: nuclear/outer positive mean ratio",
            "Step3 v7 GR translocation: log2 nuclear/outer positive mean ratio",
            "Step3 v8 GR translocation: nuclear enrichment index",
            "Step3 v8.2 GR translocation sensitivity: all-signal nuclear fraction",
            "Step3 v8.2 GR translocation sensitivity: ownership-background all-signal nuclear fraction",
            "Step3 v8.2 GR signal sensitivity: all-signal nuclear integrated",
            "Step3 v8.2 GR signal sensitivity: all-signal outer integrated",
            "Step3 v8.2 GR signal sensitivity: all-signal total local integrated",
            "Step3 v7 GR translocation: translocated review flag",
            "Step3 v7 GR retention: outer-retained review flag",
            "Step3 v7 GR ring: perinuclear signal burden",
            "Step3 v7 GR ring: distal signal burden",
            "Step3 v7 GR ring: perinuclear/distal enrichment ratio",
            "Step3 v7 GR ring: angular coverage fraction",
            "Step3 v7 GR ring: candidate review flag",
            "Step3 v8.3 eGFP reporter threshold: local background p10",
            "Step3 v8.3 eGFP reporter threshold: local signal p99",
            "Step3 v8.3 eGFP reporter threshold: dynamic range",
            "Step3 v8.3 eGFP reporter threshold: positive pixel cutoff",
            "Step3 v8.3 eGFP reporter expression QC: total local positive area fraction",
            "Step3 v8.3 eGFP reporter expression QC: total local signal burden",
            "Step3 v8.3 eGFP reporter expression QC: review pass",
            "Step3 v8.3 eGFP reporter expression QC: review reason",
            "Step3 v7 DCLK1 threshold: local background p10",
            "Step3 v7 DCLK1 threshold: local signal p99",
            "Step3 v7 DCLK1 threshold: dynamic range",
            "Step3 v7 DCLK1 threshold: positive pixel cutoff",
            "Step3 v7 DCLK1 expression QC: outer positive area fraction",
            "Step3 v7 DCLK1 expression QC: outer signal burden",
            "Step3 v8 DCLK1 expression QC: total local positive area fraction",
            "Step3 v8 DCLK1 expression QC: total local signal burden",
            "Step3 v7 DCLK1 expression QC: review pass",
            "Step3 v7 DCLK1 expression QC: review reason",
            "Step3 v8 DCLK1 signal: nuclear eGFP-positive integrated",
            "Step3 v8 DCLK1 signal: total local eGFP-positive integrated",
            "Step3 v7 DCLK1 signal: perinuclear eGFP-positive integrated",
            "Step3 v7 DCLK1 signal: distal eGFP-positive integrated",
            "Step3 v7 DCLK1 signal: total outer eGFP-positive integrated",
            "Step3 v7 DCLK1-GR overlap: retained GR area overlapping eGFP fraction",
            "Step3 v7 DCLK1-GR overlap: retained GR intensity overlapping eGFP fraction",
            "Step3 v7 DCLK1-GR overlap: retained GR overlapping eGFP integrated",
            "Step3 v7 DCLK1-GR combined: DCLK1-associated retained GR fraction of total GR",
            "Step3 v8 analysis QC: eligible cell",
            "Step3 v8 analysis QC: eligibility reason",
            "Step3 v8.1 analysis QC: eligible cell",
            "Step3 v8.1 analysis QC: eligibility reason",
            "Step3 v8.2 analysis QC: eligible cell",
            "Step3 v8.2 analysis QC: eligibility reason",
            "Step3 v8.3 analysis QC: eligible cell",
            "Step3 v8.3 analysis QC: eligibility reason"
    ]
}

void exportRowsCsv(def rows, File outFile) {
    if (rows == null || rows.isEmpty()) {
        outFile.withPrintWriter { pw -> pw.println("No rows") }
        return
    }
    def header = rows[0].keySet().toList()
    outFile.withPrintWriter { pw ->
        pw.println(header.collect { csvEscape(it) }.join(","))
        rows.each { row ->
            pw.println(header.collect { h -> csvEscape(row[h]) }.join(","))
        }
    }
}

String csvEscape(def value) {
    if (value == null)
        return ""
    if (value instanceof Double && Double.isNaN(value))
        return ""
    if (value instanceof Float && Float.isNaN(value))
        return ""
    String s = value.toString()
    if (s.contains(",") || s.contains("\"") || s.contains("\n") || s.contains("\r"))
        return '"' + s.replace('"', '""') + '"'
    return s
}
