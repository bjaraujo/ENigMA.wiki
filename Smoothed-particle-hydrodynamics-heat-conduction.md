```python
import math
from ENigMA import ENigMA

vertex1 = ENigMA.CMshNode(-0.75, -0.75, 0.0)
vertex2 = ENigMA.CMshNode(+0.75, -0.75, 0.0)
vertex3 = ENigMA.CMshNode(+0.75, +0.75, 0.0)
vertex4 = ENigMA.CMshNode(-0.75, +0.75, 0.0)

quadrilateral = ENigMA.CGeoQuadrilateral()

quadrilateral.addVertex(vertex1)
quadrilateral.addVertex(vertex2)
quadrilateral.addVertex(vertex3)
quadrilateral.addVertex(vertex4)

divisions = 40
meshSize = 1.0 / divisions

basicMesher = ENigMA.CMshBasicMesher()
basicMesher.generate(quadrilateral, divisions, divisions, True)
surfaceMesh = basicMesher.mesh()

pointMesh = ENigMA.CMshMesh()

for i in range(0, surfaceMesh.nbNodes()):
    nodeId = surfaceMesh.nodeId(i)
    node = surfaceMesh.node(nodeId)

    pointMesh.addNode(pointMesh.nextNodeId(), node)

for i in range(0, pointMesh.nbNodes()):
    nodeId = pointMesh.nodeId(i)

    element = ENigMA.CMshElement(ENigMA.ET_NODE)
    element.addNodeId(nodeId)
    
    pointMesh.addElement(pointMesh.nextElementId(), element)

# Temperature field
u = ENigMA.CPdeField()

u.setMesh(pointMesh)
u.setSimulationType(ENigMA.ST_THERMAL)
u.setDiscretMethod(ENigMA.DM_SPH)
u.setDiscretOrder(ENigMA.DO_LINEAR)
u.setDiscretLocation(ENigMA.DL_NODE)
u.setNbDofs(1)

u.init()

index = 0

for i in range(0, pointMesh.nbNodes()):
    nodeId = pointMesh.nodeId(i)
    node = pointMesh.node(nodeId)
    
    u.setValue(pointMesh.nodeIndex(nodeId), 1.0)
    
    if node.x() < -0.5:
        u.setFixedValue(pointMesh.nodeIndex(nodeId), 0.0)

    if node.x() > +0.5:
        u.setFixedValue(pointMesh.nodeIndex(nodeId), 0.0)

    if node.y() < -0.5:
        u.setFixedValue(pointMesh.nodeIndex(nodeId), 0.0)
        
    if node.y() > +0.5:
        u.setFixedValue(pointMesh.nodeIndex(nodeId), 0.0)

aKernel = ENigMA.CSphSpiky(2)
#aKernel = ENigMA.CSphGaussian(2)
#aKernel = ENigMA.CSphConvex(2)
#aKernel = ENigMA.CSphCubicSpline(2)
#aKernel = ENigMA.CSphQuintic(2)

sParticles = ENigMA.CSphParticles(aKernel)

dt = 0.001
nIter = 200

h = meshSize * 8.0
diff = 1.0
mass = 3.0 / pointMesh.nbNodes()

sParticles.init(u, mass, diff, h, dt)

t = 0
for i in range(nIter):
    print(i)
    sParticles.solve(u)
    t = t + dt

posGmsh = ENigMA.CPosGmsh()
posGmsh.save(u, "sph_03.msh", "Thermal")

for i in range(0, pointMesh.nbNodes()):
    nodeId = pointMesh.nodeId(i)
    node = pointMesh.node(nodeId)
    
    if (math.fabs(node.x() - 0.0) < 1E-6 and math.fabs(node.y() - 0.0) < 1E-6):
        index = pointMesh.nodeIndex(nodeId)

anaTemperature = ENigMA.CAnaTemperature()

alpha = 1.0
ut = anaTemperature.transientHeatConduction2D(0.0, 0.0, t, alpha)

'''
for i in range(0, pointMesh.nbNodes()):
    print(sParticles.density(i))
'''

print('Temperature at point (0.5, 0.5) (theoretical) = ' + str(ut))
print('Temperature at point (0.5, 0.5) (calculated)  = ' + str(u.value(index)))
```
![](images/sph1.png)
