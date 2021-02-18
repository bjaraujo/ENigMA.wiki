### Simulating two-dimensional heat conduction using smooth particle hydrodynamics

```
import math
from ENigMA import ENigMA

vertex1 = ENigMA.CMshNodeDouble(0.0, 0.0, 0.0)
vertex2 = ENigMA.CMshNodeDouble(1.0, 0.0, 0.0)
vertex3 = ENigMA.CMshNodeDouble(1.0, 1.0, 0.0)
vertex4 = ENigMA.CMshNodeDouble(0.0, 1.0, 0.0)

quadrilateral = ENigMA.CGeoQuadrilateralDouble()

quadrilateral.addVertex(vertex1)
quadrilateral.addVertex(vertex2)
quadrilateral.addVertex(vertex3)
quadrilateral.addVertex(vertex4)

divisions = 20
meshSize = 1.0 / divisions

basicMesher = ENigMA.CMshBasicMesherDouble()
basicMesher.generate(quadrilateral, divisions, divisions, True)
surfaceMesh = basicMesher.mesh()

# Temperature field
u = ENigMA.CPdeFieldDouble()

u.setMesh(surfaceMesh)
u.setSimulationType(ENigMA.ST_THERMAL)
u.setDiscretMethod(ENigMA.DM_SPH)
u.setDiscretOrder(ENigMA.DO_LINEAR)
u.setDiscretLocation(ENigMA.DL_NODE)
u.setNbDofs(1)

u.init()

index = 0

for i in range(0, surfaceMesh.nbNodes()):
    nodeId = surfaceMesh.nodeId(i)
    node = surfaceMesh.node(nodeId)
    
    if (math.fabs(node.x() - 0.0) < 1E-6):
        u.setFixedValue(surfaceMesh.nodeIndex(nodeId), 0.0)

    if (math.fabs(node.x() - 1.0) < 1E-6):
        u.setFixedValue(surfaceMesh.nodeIndex(nodeId), 0.0)

    if (math.fabs(node.y() - 0.0) < 1E-6):
        u.setFixedValue(surfaceMesh.nodeIndex(nodeId), 0.0)
        
    if (math.fabs(node.y() - 1.0) < 1E-6):
        u.setFixedValue(surfaceMesh.nodeIndex(nodeId), 1.0)

aKernel = ENigMA.CSphSpikyDouble(2)
#aKernel = ENigMA.CSphGaussianDouble(2)
#aKernel = ENigMA.CSphConvexDouble(2)
#aKernel = ENigMA.CSphCubicSplineDouble(2)
#aKernel = ENigMA.CSphQuinticDouble(2)

sParticles = ENigMA.CSphParticlesDouble(aKernel)

dt = 0.001
nIter = 500

h = meshSize * 5.0
diff = 1.0
mass = 1.0
rho = 1.0

sParticles.init(u, mass, rho, diff, h, dt)

for i in range(nIter):
    print(i)
    sParticles.solve(u)
    
posGmsh = ENigMA.CPosGmshDouble()
posGmsh.save(u, "sph_02.msh", "Thermal")

for i in range(0, surfaceMesh.nbNodes()):
    nodeId = surfaceMesh.nodeId(i)
    node = surfaceMesh.node(nodeId)
    
    if (math.fabs(node.x() - 0.5) < 1E-6 and math.fabs(node.y() - 0.5) < 1E-6):
        index = surfaceMesh.nodeIndex(nodeId)

anaTemperature = ENigMA.CAnaTemperatureDouble()

ut = anaTemperature.steadyStateHeatConduction2D(0.5, 0.5)

print('Temperature at point (0.5, 0.5) (theoretical) = ' + str(ut))
print('Temperature at point (0.5, 0.5) (calculated)  = ' + str(u.value(index)))
```
