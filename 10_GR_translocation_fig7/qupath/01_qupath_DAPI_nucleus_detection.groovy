// QuPath Step 1 only: DAPI nucleus detection
// ------------------------------------------------------------
// Purpose:
//   Detect DAPI nuclei only. No mCherry ring detection, no DCLK1 analysis.
//
// Channel rules:
//   1-channel image: use Channel 1 as DAPI
//   2-channel image: Channel 1 = mCherry-GR, Channel 2 = DAPI
//   3-channel image: Channel 1 = mCherry-GR, Channel 2 = eGFP-DCLK1, Channel 3 = DAPI
//   If a channel name contains DAPI/Hoechst/Nucleus/Blue, that name is used first.
//
// Output:
//   Creates PathCellObject detections with cellExpansion = 0 px, i.e. nucleus-only objects.
//   Measurements are stored inside QuPath.
// ------------------------------------------------------------

import qupath.lib.objects.PathObjects
import qupath.lib.roi.ROIs
import qupath.lib.regions.ImagePlane

// ========================== USER SETTINGS ==========================

final boolean CLEAR_EXISTING_DETECTIONS = true
final boolean USE_FULL_IMAGE_AS_PARENT = true
final String FULL_IMAGE_PARENT_NAME = "Auto full image parent"

// DAPI nucleus detection parameters from your current working setting
final boolean USE_OPENING_BY_RECONSTRUCTION = true
final double BACKGROUND_RADIUS_PX = 600.0
final double MEDIAN_FILTER_RADIUS_PX = 20.0
final double SIGMA_PX = 43.0
final double MIN_NUCLEUS_AREA_PX2 = 10000.0
final double MAX_NUCLEUS_AREA_PX2 = 310000.0
final double THRESHOLD = 25.0
final boolean SPLIT_BY_SHAPE = true
final double CELL_EXPANSION_PX = 0.0      // keep 0 for nucleus-only detection
final boolean INCLUDE_CELL_NUCLEUS = true
final boolean SMOOTH_BOUNDARIES = true
final boolean MAKE_MEASUREMENTS = true

// Optional: save image data back to the QuPath project after detection
final boolean SAVE_IMAGE_DATA = true

// ===================================================================

setImageType('FLUORESCENCE')

def imageData = getCurrentImageData()
def server = getCurrentServer()
def hierarchy = getCurrentHierarchy()

println "========== Step 1: DAPI nucleus detection only =========="
println "Image: " + (getProjectEntry()?.getImageName() ?: server.getMetadata().getName())
println "Image size: ${server.getWidth()} x ${server.getHeight()} px"

// ---------- Determine available channel names ----------
def channelNames = []
try {
    channelNames = server.getMetadata().getChannels().collect { it.getName() }
} catch (Exception e) {
    println "Could not read channel metadata directly: " + e.getMessage()
}

if (channelNames == null || channelNames.isEmpty()) {
    int n = server.nChannels()
    channelNames = (1..n).collect { "Channel ${it}" }
}

println "Available channels:"
channelNames.eachWithIndex { ch, i -> println "  ${i+1}: ${ch}" }

// ---------- Pick DAPI channel ----------
def pickDapiChannelName(List<String> names) {
    def keywords = ["dapi", "hoechst", "nucleus", "nuclei", "blue"]

    for (def name in names) {
        def lower = name.toLowerCase()
        if (keywords.any { lower.contains(it) }) {
            println "DAPI-like channel name found: ${name}"
            return name
        }
    }

    if (names.size() == 1) {
        println "No DAPI-like channel name found. 1-channel rule: using Channel 1 as DAPI."
        return names[0]
    }
    if (names.size() == 2) {
        println "No DAPI-like channel name found. 2-channel rule: Channel 2 = DAPI."
        return names[1]
    }
    if (names.size() >= 3) {
        println "No DAPI-like channel name found. 3-channel rule: Channel 3 = DAPI."
        return names[2]
    }

    throw new IllegalArgumentException("No channels found in the image.")
}

def dapiChannelName = pickDapiChannelName(channelNames)
println "Final DAPI detection channel = ${dapiChannelName}"

// ---------- Create or reuse full-image parent annotation ----------
def getOrCreateFullImageParent(String parentName) {
    def server = getCurrentServer()
    def annotations = getAnnotationObjects()
    def existing = annotations.find { it.getName() == parentName }

    if (existing != null) {
        println "Reusing existing full-image parent annotation: ${parentName}"
        return existing
    }

    def plane = ImagePlane.getDefaultPlane()
    def roi = ROIs.createRectangleROI(0, 0, server.getWidth(), server.getHeight(), plane)
    def annotation = PathObjects.createAnnotationObject(roi)
    annotation.setName(parentName)
    addObject(annotation)
    println "Created full-image parent annotation: ${parentName}"
    return annotation
}

def parentObjects = []

if (USE_FULL_IMAGE_AS_PARENT) {
    parentObjects << getOrCreateFullImageParent(FULL_IMAGE_PARENT_NAME)
} else {
    parentObjects = getSelectedObjects().findAll { it.isAnnotation() }
    if (parentObjects.isEmpty()) {
        throw new IllegalStateException("No annotation selected. Either select an annotation or set USE_FULL_IMAGE_AS_PARENT = true.")
    }
    println "Using selected annotation(s) as parent: " + parentObjects.size()
}

// Select the parent annotation(s), because WatershedCellDetection runs inside selected annotations/TMA cores
hierarchy.getSelectionModel().clearSelection()
parentObjects.each { hierarchy.getSelectionModel().setSelectedObject(it, true) }

// ---------- Clear previous detections ----------
if (CLEAR_EXISTING_DETECTIONS) {
    clearDetections()
    println "Cleared existing detections. Annotations were kept."
}

// ---------- Run QuPath watershed cell/nucleus detection ----------
def params = """
{
  "detectionImage": "${dapiChannelName}",
  "backgroundByReconstruction": ${USE_OPENING_BY_RECONSTRUCTION},
  "backgroundRadius": ${BACKGROUND_RADIUS_PX},
  "medianRadius": ${MEDIAN_FILTER_RADIUS_PX},
  "sigma": ${SIGMA_PX},
  "minArea": ${MIN_NUCLEUS_AREA_PX2},
  "maxArea": ${MAX_NUCLEUS_AREA_PX2},
  "threshold": ${THRESHOLD},
  "watershedPostProcess": ${SPLIT_BY_SHAPE},
  "cellExpansion": ${CELL_EXPANSION_PX},
  "includeNuclei": ${INCLUDE_CELL_NUCLEUS},
  "smoothBoundaries": ${SMOOTH_BOUNDARIES},
  "makeMeasurements": ${MAKE_MEASUREMENTS}
}
"""

println "Running DAPI nucleus detection with parameters:"
println params

runPlugin('qupath.imagej.detect.cells.WatershedCellDetection', params)

// ---------- Classify detections as Nucleus for easier filtering ----------
def detections = getDetectionObjects()
def nucleusClass = getPathClass("Nucleus")
detections.each { it.setPathClass(nucleusClass) }

fireHierarchyUpdate()

println "Finished DAPI nucleus detection."
println "Number of detected nucleus/cell objects: " + detections.size()

if (SAVE_IMAGE_DATA) {
    try {
        def entry = getProjectEntry()
        if (entry != null) {
            entry.saveImageData(imageData)
            println "Saved image data to project."
        } else {
            println "No project entry found; image data was not saved."
        }
    } catch (Exception e) {
        println "Could not save image data: " + e.getMessage()
    }
}

println "========== Done: Step 1 nucleus detection only =========="
