import com.google.gson.Gson
import qupath.lib.geom.Point2
import qupath.lib.objects.PathAnnotationObject
import qupath.lib.objects.classes.PathClassFactory
import qupath.lib.roi.PolygonROI
import qupath.lib.gui.scripting.QPEx



def text = new File('E:\\codes\\Multiplex_Ultivue\\global_nuclei_mask\\4650_17_S4_Tact_20x_boundary_data_qupath.json').getText('UTF-8')

// Read into a map
def map = new Gson().fromJson(text, Map)

// Extract tumor & annotations
def tumorAnnotations = map['QupathData']

// Convert to QuPath annotations
def annotations = []
for (annotation in tumorAnnotations) {
    def name = annotation['name']

    def vertices = annotation['vertices']

    def points = vertices.collect {new Point2(it[0], it[1])}
    def polygon = new PolygonROI(points)
    def pathAnnotation = new PathAnnotationObject(polygon, PathClassFactory.getPathClass(name))
    pathAnnotation.setName('Polygon')
    annotations << pathAnnotation
}

// Add to current hierarchy
QPEx.addObjects(annotations)
