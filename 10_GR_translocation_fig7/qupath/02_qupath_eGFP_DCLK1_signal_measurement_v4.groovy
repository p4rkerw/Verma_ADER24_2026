// QuPath Step 2 v4: construct-neutral eGFP-DCLK1 signal measurement
// -----------------------------------------------------------------------------
// Purpose:
//   Use existing Step 1 DAPI nucleus detections as anchors, then measure the
//   eGFP-DCLK1 signal distribution for any fluorescent DCLK1 construct.
//   Raw localization and heterogeneity measurements are valid for DCLK1-L,
//   DCLK1-DCX, and DCLK1-S433. Legacy L-like/DCX-like flags are retained only
//   for backward compatibility and must not be treated as S433 identities.
//
// Experimental channel rules:
//   2-channel eGFP-only image: Channel 1 = eGFP-DCLK1, Channel 2 = DAPI
//   2-channel mCherry-GR image: Channel 1 = mCherry-GR, Channel 2 = DAPI, no eGFP-DCLK1
//   3-channel image: Channel 1 = mCherry-GR, Channel 2 = eGFP-DCLK1, Channel 3 = DAPI
//
// Important v3 fix:
//   v2 used ImageJ ByteProcessor erode/dilate to make perinuclear masks.
//   In some QuPath/ImageJ setups this made the perinuclear/local masks empty,
//   causing blank/NaN perinuclear columns. v3 uses QuPath ROI buffering instead.
// -----------------------------------------------------------------------------

import qupath.lib.regions.RegionRequest
import qupath.imagej.tools.IJTools
import qupath.lib.objects.PathCellObject
import qupath.lib.roi.RoiTools
import qupath.lib.roi.RoiTools.CombineOp
import ij.process.ByteProcessor
import java.text.SimpleDateFormat
import groovy.transform.Field

// ============================== USER SETTINGS ===============================

final double MEASUREMENT_DOWNSAMPLE = 1.0
@Field final double OWNERSHIP_MARGIN_PX = 2.0

// Zone definitions in full-resolution pixels.
// Nuclear core = DAPI nucleus eroded inward; useful to avoid edge bleed-through.
final double NUCLEAR_CORE_EROSION_PX = 25.0

// Perinuclear band = nucleus expanded outward, subtracting nuclear core.
// This includes nuclear periphery + adjacent cytoplasm, which is useful for DCLK1-L.
final double PERINUCLEAR_BAND_OUTER_EXPANSION_PX = 120.0

// Local search zone is cell-proximal and then clipped by nearest-nucleus ownership.
final double LOCAL_SEARCH_ZONE_EXPANSION_PX = 160.0

// eGFP expression thresholds. These are starting values; tune after QC.
final double MIN_EGFP_LOCAL_MEAN_FOR_EXPRESSION = 8.0
final double MIN_EGFP_LOCAL_INTEGRATED_FOR_EXPRESSION = 5000.0

// Preliminary DCLK1-L-like perinuclear/cell-proximal flag.
final double MIN_PERINUCLEAR_TO_NUCLEAR_RATIO_FOR_LIKE_DCLK1_L = 1.25
final double MIN_PERINUCLEAR_TO_LOCAL_RATIO_FOR_LIKE_DCLK1_L = 1.20

// Preliminary diffuse/even flag.
final double MIN_EVEN_NUCLEAR_TO_PERINUCLEAR_RATIO = 0.75
final double MAX_EVEN_NUCLEAR_TO_PERINUCLEAR_RATIO = 1.35
final double MAX_LOCAL_CV_FOR_EVEN_DISTRIBUTION = 0.85

// New V3e signal-pattern classifier for DCLK1-L vs DCLK1-DCX.
// This uses the eGFP signal distribution itself, not the old perinuclear/nuclear ratio.
// Based on your representative V3 data, DCLK1-L is heterogeneous/patchy/peripheral
// with high local CV, while DCLK1-DCX is diffuse/spread/even with low local CV.
// Tune these cutoffs after visual QC if needed.
final double MIN_LOCAL_CV_FOR_DCLK1_L_PATTERN = 0.55
final double MAX_LOCAL_CV_FOR_DCLK1_DCX_PATTERN = 0.55
final double MIN_TOP10_TO_MEAN_FOR_DCLK1_L_PATTERN = 1.70
final double MAX_TOP10_TO_MEAN_FOR_DCLK1_DCX_PATTERN = 1.55
final double MIN_HETEROGENEITY_SCORE_FOR_DCLK1_L_PATTERN = 1.00
final double MAX_HETEROGENEITY_SCORE_FOR_DCLK1_DCX_PATTERN = 0.85
final double TOP_FRACTION_FOR_ENRICHMENT = 0.10

// Adaptive bright-eGFP threshold used only for shape/heterogeneity readouts.
// This is not used to decide whether the whole object is eGFP-positive;
// expression positive still uses local mean/integrated signal below.
final double BRIGHT_THRESHOLD_P50_TO_P90_FRACTION = 0.50
final double MIN_BRIGHT_THRESHOLD_ABOVE_P50 = 3.0

// Keep object names stable. Construct-neutral metrics should be used directly.
final boolean ADD_V3E_PATTERN_CALL_TO_OBJECT_NAME = false

// Preliminary nuclear-enriched flag.
final double MIN_NUCLEAR_TO_PERINUCLEAR_RATIO_FOR_NUCLEAR_ENRICHED = 1.35
final double MIN_NUCLEAR_TO_LOCAL_RATIO_FOR_NUCLEAR_ENRICHED = 1.20

// Saturation / overexposure QC. Set to -1 for auto: 8-bit -> 250, 12-bit -> 4000, 16-bit -> 64000.
final double EGFP_SATURATION_ABSOLUTE_THRESHOLD = -1.0
final double MAX_EGFP_NUCLEAR_SATURATED_FRACTION = 0.02
final double MAX_EGFP_PERINUCLEAR_SATURATED_FRACTION = 0.02
final double MAX_EGFP_LOCAL_SATURATED_FRACTION = 0.02

// If true, adds a preliminary suggested localization class as the object name.
final boolean ADD_PRELIMINARY_LOCALIZATION_CLASS = false

// If true, create a small CSV for 2-channel images saying DCLK1 was skipped.
// For most analyses, false is cleaner because 2-channel images have no DCLK1 signal.
final boolean EXPORT_SKIPPED_CSV_FOR_2CH_IMAGES = false

// Export settings. The export root is inferred from the image path:
// <parent of dated image folder>/qupath_exports/<date>/Step 2
@Field final String EXPORT_FOLDER_NAME = "qupath_exports"
final boolean SAVE_IMAGE_DATA = true

// =============================================================================

setImageType('FLUORESCENCE')

def imageData = getCurrentImageData()
def server = imageData.getServer()
def imageName = getProjectEntry()?.getImageName() ?: server.getMetadata().getName()
String serverPath = server.getPath()
String experimentFolder = inferExperimentFolder(serverPath, imageName)
String exportRootPath = inferExportRootPath(serverPath, imageName)
String exportFolderPath = new File(new File(exportRootPath, experimentFolder), "Step 2").getAbsolutePath()

println "========== Step 2 v4: construct-neutral DCLK1 signal measurement =========="
println "Image: ${imageName}"
println "Image size: ${server.getWidth()} x ${server.getHeight()} px"
println "Export folder: ${exportFolderPath}"

// ---------- Channel assignment ----------
def channelNames = []
try {
    channelNames = server.getMetadata().getChannels().collect { it.getName() }
} catch (Exception e) {
    int n = server.nChannels()
    channelNames = (1..n).collect { "Channel ${it}" }
}
if (channelNames == null || channelNames.isEmpty()) {
    int n = server.nChannels()
    channelNames = (1..n).collect { "Channel ${it}" }
}

int nChannels = channelNames.size()
println "Available channels:"
channelNames.eachWithIndex { ch, i -> println "  ${i+1}: ${ch}" }

String lowerImageName = imageName.toLowerCase()
boolean imageHasMcherryGr = lowerImageName.contains("mcherry-gr") || lowerImageName.contains("mcherry_gr")
boolean imageHasEgfpDclk1 = lowerImageName.contains("egfp") && lowerImageName.contains("dclk1")

if (nChannels < 2) {
    println "This image has ${nChannels} channel(s). Step 2 needs eGFP-DCLK1 plus DAPI."
    return
}

if (!imageHasEgfpDclk1) {
    println "No eGFP-DCLK1 construct detected in the image name. Step 2 DCLK1 measurement skipped."
    if (EXPORT_SKIPPED_CSV_FOR_2CH_IMAGES)
        exportSkippedCsv(imageName, "No eGFP-DCLK1 construct in image name", exportFolderPath)
    return
}

int egfpChannelNum
int dapiChannelNum
if (nChannels >= 3) {
    egfpChannelNum = 2
    dapiChannelNum = 3
} else if (!imageHasMcherryGr) {
    egfpChannelNum = 1
    dapiChannelNum = 2
} else {
    println "2-channel mCherry-GR image has no eGFP-DCLK1 channel. Step 2 skipped."
    if (EXPORT_SKIPPED_CSV_FOR_2CH_IMAGES)
        exportSkippedCsv(imageName, "No eGFP channel; 2-channel mCherry-GR + DAPI image", exportFolderPath)
    return
}

String egfpChannelName = channelNames[egfpChannelNum - 1]
String dapiChannelName = channelNames[dapiChannelNum - 1]
String dclk1Condition = inferDclk1Condition(imageName)

println "Channel assignment used:"
if (nChannels >= 3)
    println "  Channel 1 = mCherry-GR"
println "  Channel ${egfpChannelNum} = eGFP-DCLK1 (${egfpChannelName})"
println "  Channel ${dapiChannelNum} = DAPI (${dapiChannelName})"
println "Inferred DCLK1 condition from image name: ${dclk1Condition}"

// ---------- Get existing nuclei/cell detections ----------
def detections = getDetectionObjects().findAll { getNucleusOrObjectROI(it) != null }
if (detections.isEmpty()) {
    println "ERROR: No DAPI nucleus/cell detections found. Run Step 1 DAPI nucleus detection first."
    return
}
println "Existing detection objects found: ${detections.size()}"

// ---------- Measure DCLK1 for each detection ----------
def objectInfos = []
int objectNo = 1
for (def det in detections) {
    def roi = getNucleusOrObjectROI(det)
    objectInfos << [det: det, objectNo: objectNo, roi: roi,
                    cx: roi.getCentroidX(), cy: roi.getCentroidY()]
    objectNo++
}

int processed = 0
int skipped = 0
for (def info in objectInfos) {
    def det = info.det
    def nucleusROI = info.roi
    if (nucleusROI == null) {
        putNaNs(det)
        skipped++
        continue
    }
    try {
        measureDclk1ForDetection(
                det,
                info,
                objectInfos,
                server,
                serverPath,
                nucleusROI,
                egfpChannelNum,
                MEASUREMENT_DOWNSAMPLE,
                NUCLEAR_CORE_EROSION_PX,
                PERINUCLEAR_BAND_OUTER_EXPANSION_PX,
                LOCAL_SEARCH_ZONE_EXPANSION_PX,
                EGFP_SATURATION_ABSOLUTE_THRESHOLD,
                MAX_EGFP_NUCLEAR_SATURATED_FRACTION,
                MAX_EGFP_PERINUCLEAR_SATURATED_FRACTION,
                MAX_EGFP_LOCAL_SATURATED_FRACTION,
                MIN_EGFP_LOCAL_MEAN_FOR_EXPRESSION,
                MIN_EGFP_LOCAL_INTEGRATED_FOR_EXPRESSION,
                MIN_PERINUCLEAR_TO_NUCLEAR_RATIO_FOR_LIKE_DCLK1_L,
                MIN_PERINUCLEAR_TO_LOCAL_RATIO_FOR_LIKE_DCLK1_L,
                MIN_EVEN_NUCLEAR_TO_PERINUCLEAR_RATIO,
                MAX_EVEN_NUCLEAR_TO_PERINUCLEAR_RATIO,
                MAX_LOCAL_CV_FOR_EVEN_DISTRIBUTION,
                MIN_NUCLEAR_TO_PERINUCLEAR_RATIO_FOR_NUCLEAR_ENRICHED,
                MIN_NUCLEAR_TO_LOCAL_RATIO_FOR_NUCLEAR_ENRICHED,
                ADD_PRELIMINARY_LOCALIZATION_CLASS,
                MIN_LOCAL_CV_FOR_DCLK1_L_PATTERN,
                MAX_LOCAL_CV_FOR_DCLK1_DCX_PATTERN,
                MIN_TOP10_TO_MEAN_FOR_DCLK1_L_PATTERN,
                MAX_TOP10_TO_MEAN_FOR_DCLK1_DCX_PATTERN,
                MIN_HETEROGENEITY_SCORE_FOR_DCLK1_L_PATTERN,
                MAX_HETEROGENEITY_SCORE_FOR_DCLK1_DCX_PATTERN,
                TOP_FRACTION_FOR_ENRICHMENT,
                BRIGHT_THRESHOLD_P50_TO_P90_FRACTION,
                MIN_BRIGHT_THRESHOLD_ABOVE_P50,
                ADD_V3E_PATTERN_CALL_TO_OBJECT_NAME
        )
        processed++
    } catch (Throwable t) {
        println "WARNING: Failed to measure object ${det.getID()}: ${t.getMessage()}"
        putNaNs(det)
        skipped++
    }
}

fireHierarchyUpdate()
println "DCLK1 signal-pattern measurements complete. Processed: ${processed}; skipped: ${skipped}"

// ---------- Export CSV ----------
def outDir = new File(exportFolderPath)
outDir.mkdirs()
def timestamp = new SimpleDateFormat("yyyyMMdd_HHmmss").format(new Date())
def safeName = imageName.replaceAll("[^a-zA-Z0-9._-]", "_")
def outFile = new File(outDir, safeName + "_step2_v4_DCLK1_signal_measurements_" + timestamp + ".csv")
exportDclk1Csv(detections, outFile, imageName, dclk1Condition)
println "Exported Step 2 DCLK1 localization CSV to:"
println outFile.getAbsolutePath()

if (SAVE_IMAGE_DATA) {
    try {
        def entry = getProjectEntry()
        if (entry != null) {
            entry.saveImageData(imageData)
            println "Saved image data to project."
        }
    } catch (Exception e) {
        println "Could not save image data: " + e.getMessage()
    }
}

println "========== Done: Step 2 v4 DCLK1 signal measurement =========="

// ============================== FUNCTIONS ===================================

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

String inferDclk1Condition(String name) {
    String lower = name.toLowerCase()
    if (lower.contains("s433") || lower.contains("s466"))
        return "DCLK1-S433"
    if (lower.contains("dcx"))
        return "DCLK1-DCX"
    if (lower.contains("dclk1-l") || lower.contains("dclk1_l") || lower.contains("dclk1l"))
        return "DCLK1-L"
    if (lower.contains("dclk1"))
        return "DCLK1-unknown"
    return "unknown-3channel"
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

void measureDclk1ForDetection(def det,
                              def info,
                              def objectInfos,
                              def server,
                              String serverPath,
                              def nucleusROI,
                              int egfpChannelNum,
                              double downsample,
                              double nuclearCoreErosionPx,
                              double perinuclearExpansionPx,
                              double localExpansionPx,
                              double egfpSaturationAbsoluteThreshold,
                              double maxEgfpNuclearSaturatedFraction,
                              double maxEgfpPerinuclearSaturatedFraction,
                              double maxEgfpLocalSaturatedFraction,
                              double minEgfpLocalMeanForExpression,
                              double minEgfpLocalIntegratedForExpression,
                              double minPeriToNucRatioForDclk1L,
                              double minPeriToLocalRatioForDclk1L,
                              double minEvenNucToPeriRatio,
                              double maxEvenNucToPeriRatio,
                              double maxLocalCvForEven,
                              double minNucToPeriRatioForNuclear,
                              double minNucToLocalRatioForNuclear,
                              boolean addClass,
                              double minLocalCvForDclk1LPattern,
                              double maxLocalCvForDclk1DcxPattern,
                              double minTop10ToMeanForDclk1LPattern,
                              double maxTop10ToMeanForDclk1DcxPattern,
                              double minHeterogeneityScoreForDclk1LPattern,
                              double maxHeterogeneityScoreForDclk1DcxPattern,
                              double topFractionForEnrichment,
                              double brightThresholdP50ToP90Fraction,
                              double minBrightThresholdAboveP50,
                              boolean addV3ePatternCallToObjectName) {

    // Build buffered ROIs in full-resolution coordinates.
    def nuclearCoreROI = safeBufferROI(nucleusROI, -nuclearCoreErosionPx)
    if (!roiLooksUsable(nuclearCoreROI))
        nuclearCoreROI = nucleusROI

    def perinuclearOuterROI = safeBufferROI(nucleusROI, perinuclearExpansionPx)
    def localOuterROI = safeBufferROI(nucleusROI, localExpansionPx)
    if (!roiLooksUsable(perinuclearOuterROI))
        perinuclearOuterROI = nucleusROI
    if (!roiLooksUsable(localOuterROI))
        localOuterROI = perinuclearOuterROI

    def perinuclearBandROI = safeSubtractROI(perinuclearOuterROI, nuclearCoreROI)
    def localBandROI = safeSubtractROI(localOuterROI, nuclearCoreROI)
    if (!roiLooksUsable(perinuclearBandROI))
        perinuclearBandROI = perinuclearOuterROI
    if (!roiLooksUsable(localBandROI))
        localBandROI = localOuterROI

    // Read an expanded region around the local zone so all masks fit inside.
    double margin = 20.0
    double bx = localOuterROI.getBoundsX()
    double by = localOuterROI.getBoundsY()
    double bw = localOuterROI.getBoundsWidth()
    double bh = localOuterROI.getBoundsHeight()

    int x = Math.max(0, Math.floor(bx - margin).intValue())
    int y = Math.max(0, Math.floor(by - margin).intValue())
    int w = Math.ceil(bw + 2 * margin).intValue()
    int h = Math.ceil(bh + 2 * margin).intValue()
    if (x + w > server.getWidth())
        w = server.getWidth() - x
    if (y + h > server.getHeight())
        h = server.getHeight() - y
    if (w <= 0 || h <= 0) {
        putNaNs(det)
        return
    }

    def request = RegionRequest.createInstance(serverPath, downsample, x, y, w, h)
    def pathImage = IJTools.convertToImagePlus(server, request)
    def imp = pathImage.getImage()
    def egfpProcessor = imp.getStack().getProcessor(egfpChannelNum).convertToFloatProcessor()
    float[] egfpPixels = (float[]) egfpProcessor.getPixels()

    byte[] nucleusMaskRaw = createMask(pathImage, nucleusROI)
    byte[] nuclearCoreMaskRaw = createMask(pathImage, nuclearCoreROI)
    byte[] perinuclearMaskRaw = createMask(pathImage, perinuclearBandROI)
    byte[] localMaskRaw = createMask(pathImage, localBandROI)
    def ownershipCandidates = getOwnershipCandidates(info, objectInfos, localOuterROI, OWNERSHIP_MARGIN_PX)
    byte[] ownedMask = createOwnedMask(
            createMask(pathImage, localOuterROI), info, ownershipCandidates,
            x, y, w, h, downsample, OWNERSHIP_MARGIN_PX
    )
    byte[] nucleusMask = createAndMask(nucleusMaskRaw, ownedMask)
    byte[] nuclearCoreMask = createAndMask(nuclearCoreMaskRaw, ownedMask)
    byte[] perinuclearMask = createAndMask(perinuclearMaskRaw, ownedMask)
    byte[] localMask = createAndMask(localMaskRaw, ownedMask)

    def nuc = calculateStats(egfpPixels, nucleusMask, downsample)
    def core = calculateStats(egfpPixels, nuclearCoreMask, downsample)
    def peri = calculateStats(egfpPixels, perinuclearMask, downsample)
    def local = calculateStats(egfpPixels, localMask, downsample)

    double periToNuc = safeRatio(peri.mean, nuc.mean)
    double nucToPeri = safeRatio(nuc.mean, peri.mean)
    double periToLocal = safeRatio(peri.mean, local.mean)
    double nucToLocal = safeRatio(nuc.mean, local.mean)
    double coreToLocal = safeRatio(core.mean, local.mean)
    double localCv = safeRatio(local.sd, local.mean)

    // New V3e: analyze the distribution/shape of the eGFP signal in the local search zone.
    // This is the part intended to distinguish DCLK1-L from DCLK1-DCX.
    def pattern = calculateDclk1SignalPatternStats(
            egfpPixels,
            localMask,
            local.mean,
            local.sd,
            downsample,
            x,
            y,
            w,
            h,
            nucleusROI.getCentroidX(),
            nucleusROI.getCentroidY(),
            topFractionForEnrichment,
            brightThresholdP50ToP90Fraction,
            minBrightThresholdAboveP50
    )
    double top10ToMean = pattern.topFractionMeanToLocalMeanRatio as double
    double p95ToMean = pattern.p95ToLocalMeanRatio as double
    double p90ToMedian = pattern.p90ToMedianRatio as double
    double gini = pattern.gini as double
    double brightFraction = pattern.brightAreaFraction as double
    double brightMeanToLocalMean = pattern.brightMeanToLocalMeanRatio as double
    double heterogeneityScore = safeProduct(localCv, top10ToMean)
    double intensityWeightedDistance = pattern.intensityWeightedDistancePx as double
    double brightMeanDistance = pattern.brightMeanDistancePx as double

    double saturationThreshold = inferSaturationThreshold(egfpPixels, egfpSaturationAbsoluteThreshold)
    def satNuc = calculateSaturationStats(egfpPixels, nucleusMask, saturationThreshold)
    def satPeri = calculateSaturationStats(egfpPixels, perinuclearMask, saturationThreshold)
    def satLocal = calculateSaturationStats(egfpPixels, localMask, saturationThreshold)

    boolean overexposed =
            (!Double.isNaN(satNuc.fraction as double) && (satNuc.fraction as double) >= maxEgfpNuclearSaturatedFraction) ||
            (!Double.isNaN(satPeri.fraction as double) && (satPeri.fraction as double) >= maxEgfpPerinuclearSaturatedFraction) ||
            (!Double.isNaN(satLocal.fraction as double) && (satLocal.fraction as double) >= maxEgfpLocalSaturatedFraction)

    boolean expressed = !overexposed &&
            !Double.isNaN(local.mean) && local.mean >= minEgfpLocalMeanForExpression &&
            !Double.isNaN(local.integrated) && local.integrated >= minEgfpLocalIntegratedForExpression

    boolean dclk1LLike = expressed &&
            !Double.isNaN(periToNuc) && periToNuc >= minPeriToNucRatioForDclk1L &&
            !Double.isNaN(periToLocal) && periToLocal >= minPeriToLocalRatioForDclk1L

    boolean nuclearEnriched = expressed &&
            !Double.isNaN(nucToPeri) && nucToPeri >= minNucToPeriRatioForNuclear &&
            !Double.isNaN(nucToLocal) && nucToLocal >= minNucToLocalRatioForNuclear

    boolean diffuseEven = expressed &&
            !Double.isNaN(nucToPeri) && nucToPeri >= minEvenNucToPeriRatio && nucToPeri <= maxEvenNucToPeriRatio &&
            !Double.isNaN(localCv) && localCv <= maxLocalCvForEven

    // V3e biologically relevant pattern calls.
    // DCLK1-L: heterogeneous/patchy signal -> high CV + high top-intensity enrichment.
    // DCLK1-DCX: diffuse/even signal -> low CV + low top-intensity enrichment.
    boolean dclk1LPattern = expressed &&
            !Double.isNaN(localCv) && localCv >= minLocalCvForDclk1LPattern &&
            !Double.isNaN(top10ToMean) && top10ToMean >= minTop10ToMeanForDclk1LPattern &&
            !Double.isNaN(heterogeneityScore) && heterogeneityScore >= minHeterogeneityScoreForDclk1LPattern

    boolean dclk1DcxPattern = expressed &&
            !Double.isNaN(localCv) && localCv <= maxLocalCvForDclk1DcxPattern &&
            !Double.isNaN(top10ToMean) && top10ToMean <= maxTop10ToMeanForDclk1DcxPattern &&
            !Double.isNaN(heterogeneityScore) && heterogeneityScore <= maxHeterogeneityScoreForDclk1DcxPattern

    String patternClass
    int patternCode
    if (overexposed) {
        patternClass = "DCLK1_pattern_overexposed_review"; patternCode = -2
    } else if (!expressed) {
        patternClass = "DCLK1_pattern_low_or_no_expression"; patternCode = 0
    } else if (dclk1LPattern) {
        patternClass = "DCLK1_L_like_heterogeneous_peripheral"; patternCode = 1
    } else if (dclk1DcxPattern) {
        patternClass = "DCLK1_DCX_like_diffuse_spread"; patternCode = 2
    } else if (!Double.isNaN(localCv) && localCv >= minLocalCvForDclk1LPattern) {
        patternClass = "DCLK1_probable_L_like_by_CV_review"; patternCode = 3
    } else if (!Double.isNaN(localCv) && localCv <= maxLocalCvForDclk1DcxPattern) {
        patternClass = "DCLK1_probable_DCX_like_by_CV_review"; patternCode = 4
    } else {
        patternClass = "DCLK1_pattern_mixed_or_unclear"; patternCode = 5
    }

    String locClass
    int locCode
    if (overexposed) {
        locClass = "DCLK1_overexposed_exclude_or_review"; locCode = -2
    } else if (!expressed) {
        locClass = "DCLK1_low_or_no_expression"; locCode = 0
    } else if (dclk1LLike) {
        locClass = "DCLK1_L_like_perinuclear_cell_proximal"; locCode = 1
    } else if (nuclearEnriched) {
        locClass = "DCLK1_nuclear_enriched"; locCode = 2
    } else if (diffuseEven) {
        locClass = "DCLK1_DCX_like_diffuse_even"; locCode = 3
    } else {
        locClass = "DCLK1_mixed_or_unclear"; locCode = 4
    }

    def ml = det.getMeasurementList()
    ml.put("Step2 DCLK1: nuclear area px^2", nuc.area)
    ml.put("Step2 DCLK1: nuclear mean", nuc.mean)
    ml.put("Step2 DCLK1: nuclear integrated", nuc.integrated)
    ml.put("Step2 DCLK1: nuclear max", nuc.max)
    ml.put("Step2 DCLK1: nuclear SD", nuc.sd)

    ml.put("Step2 DCLK1: nuclear core area px^2", core.area)
    ml.put("Step2 DCLK1: nuclear core mean", core.mean)
    ml.put("Step2 DCLK1: nuclear core integrated", core.integrated)

    ml.put("Step2 DCLK1: perinuclear band area px^2", peri.area)
    ml.put("Step2 DCLK1: perinuclear band mean", peri.mean)
    ml.put("Step2 DCLK1: perinuclear band integrated", peri.integrated)
    ml.put("Step2 DCLK1: perinuclear band max", peri.max)
    ml.put("Step2 DCLK1: perinuclear band SD", peri.sd)

    ml.put("Step2 DCLK1: local search zone area px^2", local.area)
    ml.put("Step2 DCLK1: local search zone mean", local.mean)
    ml.put("Step2 DCLK1: local search zone integrated", local.integrated)
    ml.put("Step2 DCLK1: local search zone max", local.max)
    ml.put("Step2 DCLK1: local search zone SD", local.sd)
    ml.put("Step2 DCLK1: local search zone CV", localCv)

    ml.put("Step2 DCLK1: perinuclear/nuclear mean ratio", periToNuc)
    ml.put("Step2 DCLK1: nuclear/perinuclear mean ratio", nucToPeri)
    ml.put("Step2 DCLK1: perinuclear/local mean ratio", periToLocal)
    ml.put("Step2 DCLK1: nuclear/local mean ratio", nucToLocal)
    ml.put("Step2 DCLK1: nuclear core/local mean ratio", coreToLocal)

    ml.put("Step2 DCLK1: saturation threshold", saturationThreshold)
    ml.put("Step2 DCLK1: nuclear saturated fraction", satNuc.fraction)
    ml.put("Step2 DCLK1: perinuclear saturated fraction", satPeri.fraction)
    ml.put("Step2 DCLK1: local saturated fraction", satLocal.fraction)
    ml.put("Step2 DCLK1: overexposed/saturated", overexposed ? 1.0 : 0.0)
    ml.put("Step2 DCLK1: expression positive", expressed ? 1.0 : 0.0)

    ml.put("Step2 DCLK1: localization code", locCode as double)
    ml.put("Step2 DCLK1: perinuclear DCLK1-L-like flag", dclk1LLike ? 1.0 : 0.0)
    ml.put("Step2 DCLK1: nuclear-enriched flag", nuclearEnriched ? 1.0 : 0.0)
    ml.put("Step2 DCLK1: diffuse/even flag", diffuseEven ? 1.0 : 0.0)

    // New V3e DCLK1-L/DCX pattern measurements.
    ml.put("Step2 DCLK1 v3e: local P10", pattern.p10 as double)
    ml.put("Step2 DCLK1 v3e: local P50 median", pattern.p50 as double)
    ml.put("Step2 DCLK1 v3e: local P90", pattern.p90 as double)
    ml.put("Step2 DCLK1 v3e: local P95", pattern.p95 as double)
    ml.put("Step2 DCLK1 v3e: top10 mean/local mean ratio", top10ToMean)
    ml.put("Step2 DCLK1 v3e: P95/local mean ratio", p95ToMean)
    ml.put("Step2 DCLK1 v3e: P90/median ratio", p90ToMedian)
    ml.put("Step2 DCLK1 v3e: local Gini heterogeneity", gini)
    ml.put("Step2 DCLK1 v3e: bright threshold", pattern.brightThreshold as double)
    ml.put("Step2 DCLK1 v3e: bright area fraction", brightFraction)
    ml.put("Step2 DCLK1 v3e: bright mean/local mean ratio", brightMeanToLocalMean)
    ml.put("Step2 DCLK1 v3e: heterogeneity score CV*top10ratio", heterogeneityScore)
    ml.put("Step2 DCLK1 v3e: intensity-weighted distance px", intensityWeightedDistance)
    ml.put("Step2 DCLK1 v3e: bright mean distance px", brightMeanDistance)
    ml.put("Step2 DCLK1 v3e: DCLK1-L heterogeneous/peripheral flag", dclk1LPattern ? 1.0 : 0.0)
    ml.put("Step2 DCLK1 v3e: DCLK1-DCX diffuse/spread flag", dclk1DcxPattern ? 1.0 : 0.0)
    ml.put("Step2 DCLK1 v3e: pattern code", patternCode as double)

    if (addV3ePatternCallToObjectName)
        det.setName(patternClass)
    else if (addClass)
        det.setName(locClass)
}

def safeBufferROI(def roi, double distancePx) {
    try {
        def buffered = RoiTools.buffer(roi, distancePx)
        return buffered
    } catch (Throwable t) {
        println "WARNING: RoiTools.buffer failed with distance ${distancePx}: ${t.getMessage()}"
        return null
    }
}

def safeSubtractROI(def outer, def inner) {
    if (outer == null)
        return null
    if (inner == null)
        return outer
    try {
        def subtracted = RoiTools.combineROIs(outer, inner, CombineOp.SUBTRACT)
        return subtracted
    } catch (Throwable t) {
        println "WARNING: RoiTools.combineROIs SUBTRACT failed: ${t.getMessage()}"
        return outer
    }
}

boolean roiLooksUsable(def roi) {
    if (roi == null)
        return false
    try {
        if (roi.getBoundsWidth() <= 0 || roi.getBoundsHeight() <= 0)
            return false
    } catch (Throwable ignored) {
        return false
    }
    return true
}

byte[] createMask(def pathImage, def roi) {
    int w = pathImage.getImage().getWidth()
    int h = pathImage.getImage().getHeight()
    def mask = new ByteProcessor(w, h)
    if (roi == null)
        return (byte[]) mask.getPixels()
    try {
        mask.setValue(255.0)
        def roiIJ = IJTools.convertToIJRoi(roi, pathImage)
        if (roiIJ != null)
            mask.fill(roiIJ)
    } catch (Throwable t) {
        println "WARNING: Failed to rasterize ROI: ${t.getMessage()}"
    }
    return (byte[]) mask.getPixels()
}

def getOwnershipCandidates(def info, def objectInfos, def analysisROI, double marginPx) {
    double cx = info.cx as double
    double cy = info.cy as double
    double x0 = analysisROI.getBoundsX()
    double y0 = analysisROI.getBoundsY()
    double x1 = x0 + analysisROI.getBoundsWidth()
    double y1 = y0 + analysisROI.getBoundsHeight()
    double maxDx = Math.max(Math.abs(x0 - cx), Math.abs(x1 - cx))
    double maxDy = Math.max(Math.abs(y0 - cy), Math.abs(y1 - cy))
    double candidateRadius = 2.0 * Math.sqrt(maxDx * maxDx + maxDy * maxDy) + Math.max(marginPx, 0.0)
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


def calculateDclk1SignalPatternStats(float[] pixels,
                                     byte[] localMask,
                                     double localMean,
                                     double localSd,
                                     double downsample,
                                     int requestX,
                                     int requestY,
                                     int width,
                                     int height,
                                     double nucleusCentroidX,
                                     double nucleusCentroidY,
                                     double topFraction,
                                     double brightThresholdP50ToP90Fraction,
                                     double minBrightThresholdAboveP50) {
    // Collect all local-zone eGFP values.
    ArrayList<Double> vals = new ArrayList<>()
    double sum = 0.0
    double weightedDistanceSum = 0.0
    double intensitySumForDistance = 0.0

    for (int i = 0; i < pixels.length; i++) {
        if (localMask[i] == 0)
            continue
        double v = pixels[i]
        vals.add(v)
        sum += v

        int yy = (int)(i / width)
        int xx = i - yy * width
        double px = requestX + (xx + 0.5) * downsample
        double py = requestY + (yy + 0.5) * downsample
        double dx = px - nucleusCentroidX
        double dy = py - nucleusCentroidY
        double dist = Math.sqrt(dx * dx + dy * dy)
        double weight = Math.max(v, 0.0)
        weightedDistanceSum += weight * dist
        intensitySumForDistance += weight
    }

    int n = vals.size()
    if (n == 0) {
        return [
                count: 0,
                p10: Double.NaN,
                p50: Double.NaN,
                p90: Double.NaN,
                p95: Double.NaN,
                topFractionMean: Double.NaN,
                topFractionMeanToLocalMeanRatio: Double.NaN,
                p95ToLocalMeanRatio: Double.NaN,
                p90ToMedianRatio: Double.NaN,
                gini: Double.NaN,
                brightThreshold: Double.NaN,
                brightAreaFraction: Double.NaN,
                brightMean: Double.NaN,
                brightMeanToLocalMeanRatio: Double.NaN,
                intensityWeightedDistancePx: Double.NaN,
                brightMeanDistancePx: Double.NaN
        ]
    }

    Collections.sort(vals)
    double p10 = percentileSorted(vals, 0.10)
    double p50 = percentileSorted(vals, 0.50)
    double p90 = percentileSorted(vals, 0.90)
    double p95 = percentileSorted(vals, 0.95)

    int startTop = Math.max(0, Math.floor(n * (1.0 - topFraction)).intValue())
    double topSum = 0.0
    int topCount = 0
    for (int i = startTop; i < n; i++) {
        topSum += vals.get(i)
        topCount++
    }
    double topMean = topCount > 0 ? topSum / topCount : Double.NaN

    double brightThreshold = Math.max(
            p50 + (p90 - p50) * brightThresholdP50ToP90Fraction,
            p50 + minBrightThresholdAboveP50
    )

    long brightCount = 0L
    double brightSum = 0.0
    double brightDistSum = 0.0
    for (int i = 0; i < pixels.length; i++) {
        if (localMask[i] == 0)
            continue
        double v = pixels[i]
        if (v < brightThreshold)
            continue
        brightCount++
        brightSum += v

        int yy = (int)(i / width)
        int xx = i - yy * width
        double px = requestX + (xx + 0.5) * downsample
        double py = requestY + (yy + 0.5) * downsample
        double dx = px - nucleusCentroidX
        double dy = py - nucleusCentroidY
        brightDistSum += Math.sqrt(dx * dx + dy * dy)
    }

    double brightMean = brightCount > 0L ? brightSum / (double) brightCount : Double.NaN
    double brightAreaFraction = brightCount / (double) n
    double brightMeanDistance = brightCount > 0L ? brightDistSum / (double) brightCount : Double.NaN
    double intensityWeightedDistance = intensitySumForDistance > 0.0 ? weightedDistanceSum / intensitySumForDistance : Double.NaN

    double gini = calculateGiniFromSorted(vals, sum)

    return [
            count: n,
            p10: p10,
            p50: p50,
            p90: p90,
            p95: p95,
            topFractionMean: topMean,
            topFractionMeanToLocalMeanRatio: safeRatio(topMean, localMean),
            p95ToLocalMeanRatio: safeRatio(p95, localMean),
            p90ToMedianRatio: safeRatio(p90, p50),
            gini: gini,
            brightThreshold: brightThreshold,
            brightAreaFraction: brightAreaFraction,
            brightMean: brightMean,
            brightMeanToLocalMeanRatio: safeRatio(brightMean, localMean),
            intensityWeightedDistancePx: intensityWeightedDistance,
            brightMeanDistancePx: brightMeanDistance
    ]
}

double percentileSorted(ArrayList<Double> sortedVals, double q) {
    int n = sortedVals.size()
    if (n == 0)
        return Double.NaN
    if (n == 1)
        return sortedVals.get(0)
    double pos = q * (n - 1)
    int lo = Math.floor(pos).intValue()
    int hi = Math.ceil(pos).intValue()
    if (lo == hi)
        return sortedVals.get(lo)
    double frac = pos - lo
    return sortedVals.get(lo) * (1.0 - frac) + sortedVals.get(hi) * frac
}

double calculateGiniFromSorted(ArrayList<Double> sortedVals, double sum) {
    int n = sortedVals.size()
    if (n == 0 || Math.abs(sum) < 1e-12)
        return Double.NaN
    double weighted = 0.0
    for (int i = 0; i < n; i++) {
        weighted += (i + 1) * sortedVals.get(i)
    }
    return (2.0 * weighted) / (n * sum) - (n + 1.0) / n
}

double safeProduct(double a, double b) {
    if (Double.isNaN(a) || Double.isNaN(b))
        return Double.NaN
    return a * b
}


def calculateStats(float[] pixels, byte[] mask, double downsample) {
    long count = 0L
    double sum = 0.0
    double sumSq = 0.0
    double maxVal = Double.NEGATIVE_INFINITY
    for (int i = 0; i < pixels.length; i++) {
        if (mask[i] == 0)
            continue
        double v = pixels[i]
        count++
        sum += v
        sumSq += v * v
        if (v > maxVal)
            maxVal = v
    }
    if (count == 0L)
        return [count: 0L, area: 0.0, mean: Double.NaN, integrated: Double.NaN, max: Double.NaN, sd: Double.NaN]
    double mean = sum / count
    double variance = Math.max((sumSq / count) - mean * mean, 0.0)
    double sd = Math.sqrt(variance)
    double area = count * downsample * downsample
    double integrated = sum * downsample * downsample
    return [count: count, area: area, mean: mean, integrated: integrated, max: maxVal, sd: sd]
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
    return [count: count, saturatedCount: saturated, fraction: saturated / (double) count]
}

double inferSaturationThreshold(float[] pixels, double userThreshold) {
    if (userThreshold > 0)
        return userThreshold
    double maxVal = Double.NEGATIVE_INFINITY
    for (float v : pixels) {
        if (v > maxVal)
            maxVal = v
    }
    if (maxVal <= 255.0)
        return 250.0
    if (maxVal <= 4095.0)
        return 4000.0
    return 64000.0
}

double safeRatio(double numerator, double denominator) {
    if (Double.isNaN(numerator) || Double.isNaN(denominator) || Math.abs(denominator) < 1e-12)
        return Double.NaN
    return numerator / denominator
}

void putNaNs(def det) {
    def ml = det.getMeasurementList()
    getMeasurementNamesForExport().each { ml.put(it, Double.NaN) }
}

List<String> getMeasurementNamesForExport() {
    return [
            "Step2 DCLK1: nuclear area px^2",
            "Step2 DCLK1: nuclear mean",
            "Step2 DCLK1: nuclear integrated",
            "Step2 DCLK1: nuclear max",
            "Step2 DCLK1: nuclear SD",
            "Step2 DCLK1: nuclear core area px^2",
            "Step2 DCLK1: nuclear core mean",
            "Step2 DCLK1: nuclear core integrated",
            "Step2 DCLK1: perinuclear band area px^2",
            "Step2 DCLK1: perinuclear band mean",
            "Step2 DCLK1: perinuclear band integrated",
            "Step2 DCLK1: perinuclear band max",
            "Step2 DCLK1: perinuclear band SD",
            "Step2 DCLK1: local search zone area px^2",
            "Step2 DCLK1: local search zone mean",
            "Step2 DCLK1: local search zone integrated",
            "Step2 DCLK1: local search zone max",
            "Step2 DCLK1: local search zone SD",
            "Step2 DCLK1: local search zone CV",
            "Step2 DCLK1: perinuclear/nuclear mean ratio",
            "Step2 DCLK1: nuclear/perinuclear mean ratio",
            "Step2 DCLK1: perinuclear/local mean ratio",
            "Step2 DCLK1: nuclear/local mean ratio",
            "Step2 DCLK1: nuclear core/local mean ratio",
            "Step2 DCLK1: saturation threshold",
            "Step2 DCLK1: nuclear saturated fraction",
            "Step2 DCLK1: perinuclear saturated fraction",
            "Step2 DCLK1: local saturated fraction",
            "Step2 DCLK1: overexposed/saturated",
            "Step2 DCLK1: expression positive",
            "Step2 DCLK1: localization code",
            "Step2 DCLK1: perinuclear DCLK1-L-like flag",
            "Step2 DCLK1: nuclear-enriched flag",
            "Step2 DCLK1: diffuse/even flag",
            "Step2 DCLK1 v3e: local P10",
            "Step2 DCLK1 v3e: local P50 median",
            "Step2 DCLK1 v3e: local P90",
            "Step2 DCLK1 v3e: local P95",
            "Step2 DCLK1 v3e: top10 mean/local mean ratio",
            "Step2 DCLK1 v3e: P95/local mean ratio",
            "Step2 DCLK1 v3e: P90/median ratio",
            "Step2 DCLK1 v3e: local Gini heterogeneity",
            "Step2 DCLK1 v3e: bright threshold",
            "Step2 DCLK1 v3e: bright area fraction",
            "Step2 DCLK1 v3e: bright mean/local mean ratio",
            "Step2 DCLK1 v3e: heterogeneity score CV*top10ratio",
            "Step2 DCLK1 v3e: intensity-weighted distance px",
            "Step2 DCLK1 v3e: bright mean distance px",
            "Step2 DCLK1 v3e: DCLK1-L heterogeneous/peripheral flag",
            "Step2 DCLK1 v3e: DCLK1-DCX diffuse/spread flag",
            "Step2 DCLK1 v3e: pattern code"
    ]
}

void exportDclk1Csv(def detections, File outFile, String imageName, String dclk1Condition) {
    def measurementNames = getMeasurementNamesForExport()
    outFile.withPrintWriter { pw ->
        def header = ["Image", "DCLK1_condition_from_name", "Object_No", "Object_ID", "Object_name", "Centroid_X_px", "Centroid_Y_px"] + measurementNames
        pw.println(header.collect { csvEscape(it) }.join(","))
        int objectIndex = 1
        for (def det in detections) {
            def roi = getNucleusOrObjectROI(det)
            double cx = roi == null ? Double.NaN : roi.getCentroidX()
            double cy = roi == null ? Double.NaN : roi.getCentroidY()
            def ml = det.getMeasurementList()
            def row = [imageName, dclk1Condition, objectIndex, det.getID()?.toString() ?: objectIndex.toString(), det.getName() ?: "", cx, cy]
            measurementNames.each { m -> row << ml.get(m) }
            pw.println(row.collect { csvEscape(it) }.join(","))
            objectIndex++
        }
    }
}

void exportSkippedCsv(String imageName, String reason, String exportFolderPath) {
    def outDir = new File(exportFolderPath)
    outDir.mkdirs()
    def timestamp = new SimpleDateFormat("yyyyMMdd_HHmmss").format(new Date())
    def safeName = imageName.replaceAll("[^a-zA-Z0-9._-]", "_")
    def outFile = new File(outDir, safeName + "_step2_DCLK1_SKIPPED_" + timestamp + ".csv")
    outFile.withPrintWriter { pw ->
        pw.println("Image,Status,Reason")
        pw.println([imageName, "skipped", reason].collect { csvEscape(it) }.join(","))
    }
    println "Exported skipped CSV to:"
    println outFile.getAbsolutePath()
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
