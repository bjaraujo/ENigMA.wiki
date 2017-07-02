### Simulating two-dimensional Laplace equation using C#

```
var aNode1 = new CMshNodeDouble(0.0, 0.0, 0.0);
var aNode2 = new CMshNodeDouble(1.0, 0.0, 0.0);
var aNode3 = new CMshNodeDouble(1.0, 1.0, 0.0);
var aNode4 = new CMshNodeDouble(0.0, 1.0, 0.0);

var anEdgeMesh = new CMshMeshDouble();

anEdgeMesh.addNode(1, aNode1);
anEdgeMesh.addNode(2, aNode2);
anEdgeMesh.addNode(3, aNode3);
anEdgeMesh.addNode(4, aNode4);

var anElement1 = new CMshElementDouble(EElementType.ET_BEAM);
anElement1.addNodeId(1);
anElement1.addNodeId(2);

var anElement2 = new CMshElementDouble(EElementType.ET_BEAM);
anElement2.addNodeId(2);
anElement2.addNodeId(3);

var anElement3 = new CMshElementDouble(EElementType.ET_BEAM);
anElement3.addNodeId(3);
anElement3.addNodeId(4);

var anElement4 = new CMshElementDouble(EElementType.ET_BEAM);
anElement4.addNodeId(4);
anElement4.addNodeId(1);

anEdgeMesh.addElement(1, anElement1);
anEdgeMesh.addElement(2, anElement2);
anEdgeMesh.addElement(3, anElement3);
anEdgeMesh.addElement(4, anElement4);

var aMeshSize = 0.02;

anEdgeMesh.generateFaces(1E-3);

aMesher.remesh(anEdgeMesh, aMeshSize);
aMesher.generate(anEdgeMesh, 99999, aMeshSize, 0.1);

for (int i = 0; i < 3; i++)
{
    aMesher.relaxNodes(1E-5);
    aMesher.flipEdges(1E-5);
}

var T = new CPdeFieldDouble();

T.setMesh(aMesher.mesh());
T.setDiscretMethod(EDiscretMethod.DM_FEM);
T.setDiscretOrder(EDiscretOrder.DO_LINEAR);
T.setDiscretLocation(EDiscretLocation.DL_NODE);
T.setSimulationType(ESimulationType.ST_THERMAL);
T.setNbDofs(1);

// Set BC and initial conditions
T.setSize(T.mesh().nbNodes());

for (int i = 0; i < T.mesh().nbNodes(); ++i)
{

    int aNodeId = T.mesh().nodeId(i);
    var aNode = T.mesh().node(aNodeId);

    if (Math.Abs(aNode.x() + 0.0) < 1E-6)
        T.setFixedValue(i, 0.0);

    if (Math.Abs(aNode.x() - 1.0) < 1E-6)
        T.setFixedValue(i, 0.0);

    if (Math.Abs(aNode.y() + 0.0) < 1E-6)
        T.setFixedValue(i, 0.0);

    if (Math.Abs(aNode.y() - 1.0) < 1E-6)
        T.setFixedValue(i, 1.0);

    T.setValue(i, 0.0);

}

// Steady conduction in a rectangle
var aPdeEquation = new CPdeEquationDouble(ENigMA.laplacian(T));

aPdeEquation.setElimination(T);

aPdeEquation.solve(T);
```