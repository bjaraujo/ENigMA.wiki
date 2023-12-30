```python
import math
from ENigMA import ENigMA

#######################
######### FVM #########
#######################

class HeatFVM:
    def __init__(self, n):
        vertex1 = ENigMA.CMshNode(-0.5, -0.5, 0.0)
        vertex2 = ENigMA.CMshNode(+0.5, -0.5, 0.0)
        vertex3 = ENigMA.CMshNode(+0.5, +0.5, 0.0)
        vertex4 = ENigMA.CMshNode(-0.5, +0.5, 0.0)
        vertex5 = ENigMA.CMshNode(-0.5, -0.5, 0.01)
        vertex6 = ENigMA.CMshNode(+0.5, -0.5, 0.01)
        vertex7 = ENigMA.CMshNode(+0.5, +0.5, 0.01)
        vertex8 = ENigMA.CMshNode(-0.5, +0.5, 0.01)

        hexahedron = ENigMA.CGeoHexahedron()

        hexahedron.addVertex(vertex1)
        hexahedron.addVertex(vertex2)
        hexahedron.addVertex(vertex3)
        hexahedron.addVertex(vertex4)
        hexahedron.addVertex(vertex5)
        hexahedron.addVertex(vertex6)
        hexahedron.addVertex(vertex7)
        hexahedron.addVertex(vertex8)

        basicMesher = ENigMA.CMshBasicMesher()
        basicMesher.generate(hexahedron, n, n, 1, False)
        volumeMesh = basicMesher.mesh()

        volumeMesh.generateFaces(1E-6);
        volumeMesh.calculateFaceCentroid();
        volumeMesh.calculateElementCentroid();
        
        # Temperature field
        self.u = ENigMA.CPdeField()

        self.u.setMesh(volumeMesh)
        self.u.setSimulationType(ENigMA.ST_THERMAL)
        self.u.setDiscretMethod(ENigMA.DM_FVM)
        self.u.setDiscretOrder(ENigMA.DO_LINEAR)
        self.u.setDiscretLocation(ENigMA.DL_ELEMENT_CENTER)
        self.u.setNbDofs(1)

    def applyBC(self):
        self.u.setSize(self.u.mesh().nbElements())
        for i in range(0, self.u.mesh().nbElements()):
            self.u.setValue(i, 1.0);

        for i in range(0, self.u.mesh().nbFaces()):
            faceId = self.u.mesh().faceId(i)
            face = self.u.mesh().face(faceId)
            
            if (math.fabs(self.u.mesh().faceCentroid(faceId).x() + 0.5) < 1E-6):
                fixedBC = ENigMA.CPdeBoundaryCondition(ENigMA.BT_GENERIC_FIXED_VALUE);
                fixedBC.addCondition(ENigMA.CT_GENERIC_FIXED_VALUE, 0.0);
                self.u.addBCFace(faceId, fixedBC);

            if (math.fabs(self.u.mesh().faceCentroid(faceId).x() - 0.5) < 1E-6):
                fixedBC = ENigMA.CPdeBoundaryCondition(ENigMA.BT_GENERIC_FIXED_VALUE);
                fixedBC.addCondition(ENigMA.CT_GENERIC_FIXED_VALUE, 0.0);
                self.u.addBCFace(faceId, fixedBC);

            if (math.fabs(self.u.mesh().faceCentroid(faceId).y() + 0.5) < 1E-6):
                fixedBC = ENigMA.CPdeBoundaryCondition(ENigMA.BT_GENERIC_FIXED_VALUE);
                fixedBC.addCondition(ENigMA.CT_GENERIC_FIXED_VALUE, 0.0);
                self.u.addBCFace(faceId, fixedBC);

            if (math.fabs(self.u.mesh().faceCentroid(faceId).y() - 0.5) < 1E-6):
                fixedBC = ENigMA.CPdeBoundaryCondition(ENigMA.BT_GENERIC_FIXED_VALUE);
                fixedBC.addCondition(ENigMA.CT_GENERIC_FIXED_VALUE, 0.0);
                self.u.addBCFace(faceId, fixedBC);

    def solve(self, dt, iter):
        time = dt * iter
        
        for i in range(0, iter):
            sleSystem = ENigMA.ddt(self.u)*1.0/dt + ENigMA.laplacian(self.u)
            sleSystem.setRhs(0)

            pdeEquation = ENigMA.CPdeEquation(sleSystem)
            pdeEquation.solve(self.u)

    def save(self):
        posGmsh = ENigMA.CPosGmsh()
        posGmsh.save(self.u, "fvm.msh", "Thermal")

    def probe(self, x, y):
        index = 0
        for i in range(0, self.u.mesh().nbElements()):
            elementId = self.u.mesh().elementId(i)
            if (math.fabs(self.u.mesh().elementCentroid(elementId).x() - x) < 1E-6 and math.fabs(self.u.mesh().elementCentroid(elementId).y() - y) < 1E-6):
                index = self.u.mesh().elementIndex(elementId)

        return self.u.value(index)

#######################
######### FEM #########
#######################

class HeatFEM:
    def __init__(self, n):
        vertex1 = ENigMA.CMshNode(-0.5, -0.5, 0.0)
        vertex2 = ENigMA.CMshNode(-0.5, +0.5, 0.0)
        vertex3 = ENigMA.CMshNode(+0.5, +0.5, 0.0)
        vertex4 = ENigMA.CMshNode(+0.5, -0.5, 0.0)

        quadrilateral = ENigMA.CGeoQuadrilateral()

        quadrilateral.addVertex(vertex1)
        quadrilateral.addVertex(vertex2)
        quadrilateral.addVertex(vertex3)
        quadrilateral.addVertex(vertex4)

        basicMesher = ENigMA.CMshBasicMesher()
        basicMesher.generate(quadrilateral, n, n, True)
        surfaceMesh = basicMesher.mesh()
        
        # Temperature field
        self.u = ENigMA.CPdeField()

        self.u.setMesh(surfaceMesh)
        self.u.setSimulationType(ENigMA.ST_THERMAL)
        self.u.setDiscretMethod(ENigMA.DM_FEM)
        self.u.setDiscretOrder(ENigMA.DO_LINEAR)
        self.u.setDiscretLocation(ENigMA.DL_NODE)
        self.u.setNbDofs(1)

    def applyBC(self):
        self.u.setSize(self.u.mesh().nbNodes())

        for i in range(0, self.u.mesh().nbNodes()):
            nodeId = self.u.mesh().nodeId(i)
            node = self.u.mesh().node(nodeId)

            self.u.setValue(i, 1.0);
            
            if (math.fabs(node.x() + 0.5) < 1E-6):
                self.u.setFixedValue(i, 0.0)

            if (math.fabs(node.x() - 0.5) < 1E-6):
                self.u.setFixedValue(i, 0.0)

            if (math.fabs(node.y() + 0.5) < 1E-6):
                self.u.setFixedValue(i, 0.0)
                
            if (math.fabs(node.y() - 0.5) < 1E-6):
                self.u.setFixedValue(i, 0.0)
        
    def solve(self, dt, iter):
        time = dt * iter
        
        for i in range(0, iter):
            sleSystem = ENigMA.ddt(self.u)*1.0/dt - ENigMA.laplacian(self.u)
            sleSystem.setRhs(0)

            pdeEquation = ENigMA.CPdeEquation(sleSystem)
            pdeEquation.setElimination(self.u)
            pdeEquation.solve(self.u)

    def save(self):
        posGmsh = ENigMA.CPosGmsh()
        posGmsh.save(self.u, "fem.msh", "Thermal")

    def probe(self, x, y):
        index = 0
        for i in range(0, self.u.mesh().nbNodes()):
            nodeId = self.u.mesh().nodeId(i)
            node = self.u.mesh().node(nodeId)
            
            if (math.fabs(node.x() - x) < 1E-6 and math.fabs(node.y() - y) < 1E-6):
                index = self.u.mesh().nodeIndex(nodeId)
        
        return self.u.value(index)

#######################
######### SPH #########
#######################

class HeatSPH:
    def __init__(self, n):
        self.meshSize = 1 / n
    
        vertex1 = ENigMA.CMshNode(-0.75, -0.75, 0.0)
        vertex2 = ENigMA.CMshNode(+0.75, -0.75, 0.0)
        vertex3 = ENigMA.CMshNode(+0.75, +0.75, 0.0)
        vertex4 = ENigMA.CMshNode(-0.75, +0.75, 0.0)

        quadrilateral = ENigMA.CGeoQuadrilateral()

        quadrilateral.addVertex(vertex1)
        quadrilateral.addVertex(vertex2)
        quadrilateral.addVertex(vertex3)
        quadrilateral.addVertex(vertex4)

        basicMesher = ENigMA.CMshBasicMesher()
        basicMesher.generate(quadrilateral, n, n, True)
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
        self.u = ENigMA.CPdeField()

        self.u.setMesh(pointMesh)
        self.u.setSimulationType(ENigMA.ST_THERMAL)
        self.u.setDiscretMethod(ENigMA.DM_SPH)
        self.u.setDiscretOrder(ENigMA.DO_LINEAR)
        self.u.setDiscretLocation(ENigMA.DL_NODE)
        self.u.setNbDofs(1)

    def applyBC(self):
        self.u.init()

        for i in range(0, self.u.mesh().nbNodes()):
            nodeId = self.u.mesh().nodeId(i)
            node = self.u.mesh().node(nodeId)
            
            self.u.setValue(i, 1.0)
            
            if node.x() < -0.5:
                self.u.setFixedValue(i, 0.0)

            if node.x() > +0.5:
                self.u.setFixedValue(i, 0.0)

            if node.y() < -0.5:
                self.u.setFixedValue(i, 0.0)
                
            if node.y() > +0.5:
                self.u.setFixedValue(i, 0.0)
                
    def solve(self, dt, iter):
        aKernel = ENigMA.CSphSpiky(2)
        #aKernel = ENigMA.CSphGaussian(2)
        #aKernel = ENigMA.CSphConvex(2)
        #aKernel = ENigMA.CSphCubicSpline(2)
        #aKernel = ENigMA.CSphQuintic(2)

        sParticles = ENigMA.CSphParticles(aKernel)

        h = self.meshSize * 8.0
        diff = 1.0
        mass = 3.0 / self.u.mesh().nbNodes()

        sParticles.init(self.u, mass, diff, h, dt)

        t = 0
        for i in range(iter):
            sParticles.solve(self.u)
            t = t + dt
    
    def save(self):
        posGmsh = ENigMA.CPosGmsh()
        posGmsh.save(self.u, "sph.msh", "Thermal")

    def probe(self, x, y):
        index = 0
        for i in range(0, self.u.mesh().nbNodes()):
            nodeId = self.u.mesh().nodeId(i)
            node = self.u.mesh().node(nodeId)
            
            if (math.fabs(node.x() - x) < 1E-6 and math.fabs(node.y() - y) < 1E-6):
                index = self.u.mesh().nodeIndex(nodeId)
        
        return self.u.value(index)

dt = 0.01
iter = 10
time = iter * dt

fvm = HeatFVM(65)
fvm.applyBC()
fvm.solve(dt, iter)
fvm.save()
Tfvm = fvm.probe(0, 0)

fem = HeatFEM(32)
fem.applyBC()
fem.solve(dt, iter)
fem.save()
Tfem = fem.probe(0, 0)

sph = HeatSPH(40)
sph.applyBC()
sph.solve(dt/10, iter*10)
sph.save()
Tsph = sph.probe(0, 0)

analytical = ENigMA.CAnaTemperature()
T0 = analytical.transientHeatConduction2D(0.0, 0.0, time, 1.0)
print('Temperature at point (0.0, 0.0) (theoretical) = ' + str(T0))
print('Temperature at point (0.0, 0.0) (calculated - FVM)  = ' + str(Tfvm))
print('Temperature at point (0.0, 0.0) (calculated - FEM)  = ' + str(Tfem))
print('Temperature at point (0.0, 0.0) (calculated - SPH)  = ' + str(Tsph))
```
