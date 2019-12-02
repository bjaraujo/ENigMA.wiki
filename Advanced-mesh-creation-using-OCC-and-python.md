
### Advanced surface and volume mesh creation using OCC and python ###

```
#!/usr/bin/env python

import math
import sys

from OCC.Display.SimpleGui import init_display
from OCC import BRepTools
from OCC.Geom import Geom_Curve
from OCC.GeomAbs import GeomAbs_Circle
from OCC.GeomLProp import GeomLProp_CLProps
from OCC.gp import gp_Pnt2d, gp_Pnt, gp_Vec, gp_Trsf
from OCC.TColgp import TColgp_Array1OfPnt
from OCC.Poly import Poly_Array1OfTriangle, Poly_Triangle, Poly_Triangulation
from OCC.Precision import precision_Confusion
from OCC.BRepGProp import brepgprop_LinearProperties
from OCC.GProp import GProp_GProps
from OCC.BRepPrimAPI import BRepPrimAPI_MakeBox
from OCC.BRepPrimAPI import BRepPrimAPI_MakeCylinder
from OCC.BRepAlgoAPI import BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCC.BRepAdaptor import BRepAdaptor_Curve
from OCC.BRepBuilderAPI import BRepBuilderAPI_MakeEdge, BRepBuilderAPI_Transform
from OCC.BRepFilletAPI import BRepFilletAPI_MakeFillet,BRepFilletAPI_MakeChamfer
from OCC.BRep import BRep_Builder, BRep_Tool, BRep_Tool_Curve, BRep_Tool_Surface, BRep_Tool_CurveOnSurface
from OCC.TopExp import TopExp_Explorer
from OCC.TopoDS import TopoDS_Compound, topods_Face, topods_Wire, topods_Edge
from OCC.TopAbs import TopAbs_FACE, TopAbs_WIRE, TopAbs_EDGE, TopAbs_REVERSED

from ENigMA import ENigMA

display, start_display, add_menu, add_function_to_menu = init_display()

def computeScaleOnFace(face):
    
    W = BRepTools.breptools().OuterWire(face)

    xmin = +1E+30
    xmax = -1E+30
    ymin = +1E+30
    ymax = -1E+30

    nbp = 23
    sx = 1.0
    sy = 1.0

    wexp = TopExp_Explorer(W, TopAbs_EDGE)

    while wexp.More():

        E = topods_Edge(wexp.Current())
        C2d, f, l = BRep_Tool_CurveOnSurface(E, face)
        du = (l - f) / nbp
        
        for i in range(1, nbp):
            param = f + i * du
            p = C2d.GetObject().Value(param)
            if (p.X() < xmin):
                xmin = p.X()
            if (p.X() > xmax):
                xmax = p.X()
            if (p.Y() < ymin):
                ymin = p.Y()
            if (p.Y() > ymax):
                ymax = p.Y()
        
        wexp.Next()
        
    xmoy = (xmax + xmin) / 2.0
    ymoy = (ymax + ymin) / 2.0
    xsize = xmax - xmin
    ysize = ymax - ymin

    S = BRep_Tool_Surface(face)
    
    length_x = 0.0
    length_y = 0.0

    PX0 = S.GetObject().Value(xmin, ymoy)
    PY0 = S.GetObject().Value(xmoy, ymin)

    dx = xsize / nbp
    dy = ysize / nbp

    for i in range(1, nbp):
        x = xmin + i * dx
        PX = S.GetObject().Value(x, ymoy)
        y = ymin + i * dy
        PY = S.GetObject().Value(xmoy, y)
        length_x += PX.Distance(PX0)
        length_y += PY.Distance(PY0)
        PX0 = PX
        PY0 = PY

    sx = length_x / xsize
    sy = length_y / ysize

    xyratio = xsize*sx/(ysize*sy)
    maxratio = 1.e2

    if (xyratio > maxratio):
        sy *= xyratio / maxratio
    elif (xyratio < 1./maxratio):
        sx *= 1 / xyratio / maxratio
    
    return [sx, sy]

# Add point to mesh
def addPointToMesh(mesh, point, rtree, tol):
    
    node = ENigMA.CMshNodeDouble(point.X(), point.Y(), point.Z())
       
    boundingBox = ENigMA.CGeoBoundingBoxDouble() 

    boundingBox.addCoordinate(node)
    boundingBox.grow(tol)
    
    node_list = ENigMA.StdVectorInt()
    
    rtree.find(node_list, boundingBox, tol)

    if node_list.size() > 0:
        return node_list[0]
           
    node_id = mesh.nextNodeId()
    mesh.addNode(node_id, node)
    rtree.addGeometricObject(node_id, boundingBox)
        
    return node_id
    
# Discretize OCC edge        
def discretizeEdge(edge_mesh, occ_face, occ_edge, last_face_id, rtree, sx, sy, reverse, h, tol):

    reverse_edge = (occ_face.Orientation() == TopAbs_REVERSED) ^ (occ_edge.Orientation() == TopAbs_REVERSED)
    
    if (reverse):
        reverse_edge = not reverse_edge
    
    occ_curve, s0, s1 = BRep_Tool_Curve(occ_edge)

    if (occ_curve is not None):
        props = GeomLProp_CLProps(occ_curve, (s0 + s1) * 0.5, 2, precision_Confusion())
        curvature = props.Curvature()
    else:
        curvature = 0.0
        
    System = GProp_GProps()
    brepgprop_LinearProperties(occ_edge, System)
    length = System.Mass()

    occ_curve2d, s0, s1 = BRep_Tool_CurveOnSurface(occ_edge, occ_face)
        
    if (reverse_edge):
        occ_point_1 = occ_curve2d.GetObject().Value(s1)
    else:
        occ_point_1 = occ_curve2d.GetObject().Value(s0)

    occ_point_1.SetX(occ_point_1.X() * sx)
    occ_point_1.SetY(occ_point_1.Y() * sy)
    
    first_node_id = addPointToMesh(edge_mesh, gp_Pnt(occ_point_1.X(), occ_point_1.Y(), 0.0), rtree, tol)
    
    nDiv = int(math.ceil(length / h))
    
    adaptorCurve = BRepAdaptor_Curve(occ_edge)

    if (adaptorCurve.GetType() == GeomAbs_Circle):
        nDiv = max(int(abs(s1 - s0) / math.pi * 3), nDiv)
    else:
        if (curvature > 0.0 and nDiv < 2):
            nDiv = 2
        
    d = (s1 - s0) / nDiv
    
    prev_node_id = first_node_id

    for i in range(0, nDiv):
    
        if (reverse_edge):
            occ_point = occ_curve2d.GetObject().Value(s1 - (i + 1) * d)
        else:
            occ_point = occ_curve2d.GetObject().Value(s0 + (i + 1) * d)

        occ_point.SetX(occ_point.X() * sx)
        occ_point.SetY(occ_point.Y() * sy)

        node_id = addPointToMesh(edge_mesh, gp_Pnt(occ_point.X(), occ_point.Y(), 0.0), rtree, tol)

        if (prev_node_id != node_id):

            element = ENigMA.CMshElementDouble(ENigMA.ET_BEAM)
            
            element.addNodeId(prev_node_id)
            element.addNodeId(node_id)

            elementId = edge_mesh.nextElementId()
            edge_mesh.addElement(elementId, element)
            
        prev_node_id = node_id

    if (reverse_edge):
        occ_point2 = occ_curve2d.GetObject().Value(s0)
    else:
        occ_point2 = occ_curve2d.GetObject().Value(s1)

    occ_point2.SetX(occ_point2.X() * sx)
    occ_point2.SetY(occ_point2.Y() * sy)

    last_node_id = addPointToMesh(edge_mesh, gp_Pnt(occ_point2.X(), occ_point2.Y(), 0.0), rtree, tol)

    element = ENigMA.CMshElementDouble(ENigMA.ET_BEAM)

    element.addNodeId(prev_node_id)
    element.addNodeId(last_node_id)

    elementId = edge_mesh.nextElementId()       
    edge_mesh.addElement(elementId, element)

# Save mesh to file    
def saveMeshFile(mesh, name, index):
    
    pdeField = ENigMA.CPdeFieldDouble()
    pdeField.setMesh(mesh)
    posGmsh = ENigMA.CPosGmshDouble()
    posGmsh.save(pdeField, name + str(index) + ".msh", "tris");
    
# Mesh an OCC surface         
def meshSurface(surf_mesh, occ_face, index, h, tol):
        
    print('Meshing face', index + 1, '...')
    
    rtree = ENigMA.CGeoRtreeDouble()
    
    edge_mesh = ENigMA.CMshMeshDouble()
                
    sx, sy = computeScaleOnFace(occ_face)

    wex = TopExp_Explorer(occ_face, TopAbs_WIRE)
    while wex.More():
        occ_wire = topods_Wire(wex.Current())
        wex.Next()

        first_face_id = edge_mesh.nextFaceId()
        last_face_id = first_face_id

        eex = TopExp_Explorer(occ_wire, TopAbs_EDGE)
        while eex.More():
            occ_edge = topods_Edge(eex.Current())
            discretizeEdge(edge_mesh, occ_face, occ_edge, last_face_id, rtree, sx, sy, False, h, tol)
            eex.Next()

        # close
        edge_mesh.face(first_face_id).setPairFaceId(last_face_id)
        edge_mesh.face(last_face_id).setPairFaceId(first_face_id)

    edge_mesh.mergeNodes(tol)
    edge_mesh.generateFaces(tol)
        
    #saveMeshFile(edge_mesh, "edge", index)
        
    mesher = ENigMA.CMshTriangleMesherDouble()
        
    mesher.generate(edge_mesh, 99999, h, 0.1, tol)
    mesher.flipEdges()
    mesher.relaxNodes()
    mesher.flipEdges()

    mesh = mesher.mesh()
        
    #saveMeshFile(mesh, "face", index)
        
    pnts = []
    
    for i in range(0, mesh.nbNodes()):

        node_id = mesh.nodeId(i)
        node = mesh.node(node_id)

        occ_point = getPointFromSurfaceUV(occ_face, gp_Pnt2d(node.x() / sx, node.y() / sy))
        
        mesh.node(node_id).setX(occ_point.X())
        mesh.node(node_id).setY(occ_point.Y())
        mesh.node(node_id).setZ(occ_point.Z())
        
        pnts.append(occ_point)
    
    tris = []
    
    for i in range(0, mesh.nbElements()):
        
        element_id = mesh.elementId(i)

        element = mesh.element(element_id)

        if (occ_face.Orientation() == TopAbs_REVERSED):
            element.invert()

        if (element.elementType() == ENigMA.ET_TRIANGLE):

            node_id1 = element.nodeId(0)
            node_id2 = element.nodeId(1)
            node_id3 = element.nodeId(2)

            n1 = mesh.nodeIndex(node_id1)
            n2 = mesh.nodeIndex(node_id2)
            n3 = mesh.nodeIndex(node_id3)

            tri = Poly_Triangle(n1 + 1, n2 + 1, n3 + 1)
            tris.append(tri)
            
    surf_mesh.addMesh(mesh)
            
    return pnts, tris

# Project point onto surface    
def getPointFromSurfaceUV(occ_face, occ_point):

    surf = BRep_Tool_Surface(occ_face)

    u = occ_point.Coord().X()
    v = occ_point.Coord().Y()
 
    return surf.GetObject().Value(u, v)

def meshShape(shape, h, tol):
    
    comp = TopoDS_Compound()
    builder = BRep_Builder()
    builder.MakeCompound(comp)
    
    print('Surface meshing ...')
    
    surf_mesh = ENigMA.CMshMeshDouble()
    
    index = 0
    
    fex = TopExp_Explorer(shape, TopAbs_FACE)
    while fex.More():
        occ_face = topods_Face(fex.Current())
        
        pnts, tris = meshSurface(surf_mesh, occ_face, index, h, tol)
                
        tab = TColgp_Array1OfPnt(1, len(pnts))
                
        for j in range(0, len(pnts)):
            tab.SetValue(j + 1, pnts[j])
    
        for j in range(0, len(tris)):
            index1, index2, index3 = tris[j].Get()
            for j in range(1, 4):
                if j == 1:
                    m = index1
                    n = index2
                elif j == 2:
                    n = index3
                elif j == 3:
                    m = index2
                me = BRepBuilderAPI_MakeEdge(tab.Value(m), tab.Value(n))
                if me.IsDone():
                    builder.Add(comp, me.Edge())
        
        index = index + 1
        
        fex.Next()
            
    surf_mesh.mergeNodes(tol)
    surf_mesh.generateFaces(tol);
    
    #saveMeshFile(surf_mesh, "surf", 0)

    print('Number of nodes:', surf_mesh.nbNodes())
    print('Number of elements:', surf_mesh.nbElements())
    
    print('Done.')
    
    print('Volume meshing ...')
    
    mesher = ENigMA.CMshTetrahedronMesherDouble()
        
    mesher.generate(surf_mesh, 99999, h, 0.1, tol)
    
    vol_mesh = mesher.mesh()
    
    print('Number of nodes:', vol_mesh.nbNodes())
    print('Number of elements:', vol_mesh.nbElements())
    
    print('Done.')
     
    return comp
    
def displayShapeAndMesh(shape, comp):

    display.EraseAll()
    display.DisplayShape(shape)
    display.DisplayShape(comp, update=True)
    display.FitAll()
    
def makeShape():

    box = BRepPrimAPI_MakeBox(100.0, 50.0, 4.0).Shape() 
    cylinder1 = BRepPrimAPI_MakeCylinder(3.5, 10.0).Shape() 
    
    move = gp_Trsf()
    
    cut = box
    
    for i in range(0, 9):
        for j in range(0, 4):
            move.SetTranslation(gp_Vec(i*10 + 10, j*10 + 10, 0.0))
            cylinder_copy = BRepBuilderAPI_Transform(cylinder1, move, True).Shape()
            cut = BRepAlgoAPI_Cut(cut, cylinder_copy).Shape()
        
    cylinder2 = BRepPrimAPI_MakeCylinder(6.0, 10.0).Shape()  

    move.SetTranslation(gp_Vec(0, 0, 0.0))
    cylinder_copy = BRepBuilderAPI_Transform(cylinder2, move, True).Shape()
    cut = BRepAlgoAPI_Cut(cut, cylinder_copy).Shape()

    move.SetTranslation(gp_Vec(100, 0, 0.0))
    cylinder_copy = BRepBuilderAPI_Transform(cylinder2, move, True).Shape()
    cut = BRepAlgoAPI_Cut(cut, cylinder_copy).Shape()
    
    move.SetTranslation(gp_Vec(100, 50, 0.0))
    cylinder_copy = BRepBuilderAPI_Transform(cylinder2, move, True).Shape()
    cut = BRepAlgoAPI_Cut(cut, cylinder_copy).Shape()

    move.SetTranslation(gp_Vec(0, 50, 0.0))
    cylinder_copy = BRepBuilderAPI_Transform(cylinder2, move, True).Shape()
    cut = BRepAlgoAPI_Cut(cut, cylinder_copy).Shape()
            
    shape = cut
    
    return shape
        
def doShape():

    shape = makeShape()
    comp = meshShape(shape, 2.0, 1E-3)
    
    displayShapeAndMesh(shape, comp)
                        
def exit(event=None):
    sys.exit()
    
if __name__ == '__main__':
    doShape()
    start_display()
    
```
