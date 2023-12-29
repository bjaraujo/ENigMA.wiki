### Creating a two-dimensional triangular mesh using C#

![](images/mesh1.png)

```
var aNode1 = new CMshNode(0.0, 0.0, 0.0);
var aNode2 = new CMshNode(1.0, 0.0, 0.0);
var aNode3 = new CMshNode(1.0, 1.0, 0.0);
var aNode4 = new CMshNode(0.0, 1.0, 0.0);

var anEdgeMesh = new CMshMesh();

anEdgeMesh.addNode(1, aNode1);
anEdgeMesh.addNode(2, aNode2);
anEdgeMesh.addNode(3, aNode3);
anEdgeMesh.addNode(4, aNode4);

var anElement1 = new CMshElement(EElementType.ET_BEAM);
anElement1.addNodeId(1);
anElement1.addNodeId(2);

var anElement2 = new CMshElement(EElementType.ET_BEAM);
anElement2.addNodeId(2);
anElement2.addNodeId(3);

var anElement3 = new CMshElement(EElementType.ET_BEAM);
anElement3.addNodeId(3);
anElement3.addNodeId(4);

var anElement4 = new CMshElement(EElementType.ET_BEAM);
anElement4.addNodeId(4);
anElement4.addNodeId(1);

anEdgeMesh.addElement(1, anElement1);
anEdgeMesh.addElement(2, anElement2);
anEdgeMesh.addElement(3, anElement3);
anEdgeMesh.addElement(4, anElement4);

var aMeshSize = 0.026;

anEdgeMesh.generateFaces(1E-3);

var aMesher = new CMshTriangleMesher();

aMesher.remesh(anEdgeMesh, aMeshSize);
aMesher.generate(anEdgeMesh, 99999, aMeshSize, aMeshSize, aMeshSize, 1E-6);

aMesher.flipEdges();
aMesher.relaxNodes();

```