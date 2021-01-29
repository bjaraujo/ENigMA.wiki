### Creating a mesh ###

```
#include <iostream>
#include <iomanip>

#include <time.h>

#include "MshTriangleMesher.hpp"                    // Planar advancing-front triangular mesher
#include "PosGmsh.hpp"                              // Gmsh input/output 

using namespace ENigMA::geometry;                   // Use geometry namespace
using namespace ENigMA::mesh;                       // Use mesh namespace
using namespace ENigMA::post;                       // Use post namespace
using namespace ENigMA::pde;                        // Use PDE namespace

void Example1(const double meshSize, const int maxEle)
{

    CMshTriangleMesher<double> aTriangleMesher;     // Triangular mesher class

    CMshMesh<double> anEdgeMesh;                    // Mesh class that represents the boundary

    CMshNode<double> aNode1;                        // Node 1
    aNode1 << 0.0, 0.0, 0.0;
    anEdgeMesh.addNode(0, aNode1);

    CMshNode<double> aNode2;                        // Node 2
    aNode2 << 1.0, 0.0, 0.0;
    anEdgeMesh.addNode(1, aNode2);

    CMshNode<double> aNode3;                        // Node 3
    aNode3 << 1.0, 1.0, 0.0;
    anEdgeMesh.addNode(2, aNode3);

    CMshNode<double> aNode4;                        // Node 4
    aNode4 << 0.0, 1.0, 0.0;
    anEdgeMesh.addNode(3, aNode4);

    CMshElement<double> anElement1(ET_BEAM);        // Edge 1 
    anElement1.addNodeId(0);
    anElement1.addNodeId(1);
    anEdgeMesh.addElement(0, anElement1);

    CMshElement<double> anElement2(ET_BEAM);        // Edge 2       
    anElement2.addNodeId(1);
    anElement2.addNodeId(2);
    anEdgeMesh.addElement(1, anElement2);

    CMshElement<double> anElement3(ET_BEAM);        // Edge 3
    anElement3.addNodeId(2);
    anElement3.addNodeId(3);
    anEdgeMesh.addElement(2, anElement3);

    CMshElement<double> anElement4(ET_BEAM);        // Edge 4
    anElement4.addNodeId(3);
    anElement4.addNodeId(0);
    anEdgeMesh.addElement(3, anElement4);

    anEdgeMesh.generateFaces(1E-3);                 // Compute edge connectivity (no need to stitch by hand)       

    clock_t start, finish;

    start = clock();

    aTriangleMesher.remesh(anEdgeMesh, meshSize);                       // Remesh the edge to have the desired mesh size
    aTriangleMesher.generate(anEdgeMesh, maxEle, meshSize, 0.1, 1E-4);  // Generate triangular mesh using the edge mesh (boundary)

    aTriangleMesher.collapseEdges(meshSize, 1E-4);                      // Colapse edges based on edge size
    
    aTriangleMesher.relaxNodes(1E-4);                                   // Relax nodes to increase mesh quality

    finish = clock();

    std::cout << "Finished in about " << std::setprecision(2) << (double)(finish - start) / CLOCKS_PER_SEC << " seconds." << std::endl;

    CMshMesh<double> aSurfaceMesh;
    aSurfaceMesh = aTriangleMesher.mesh();

    std::cout << "Number of elements: " << aSurfaceMesh.nbElements() << std::endl;

    CPdeField<double> T;
    CPosGmsh<double> aPosGmsh;

    T.setMesh(anEdgeMesh);
    aPosGmsh.save(T, "edge_tris.msh", "beams");              // Save boundary to Gmsh

    T.setMesh(aSurfaceMesh);
    aPosGmsh.save(T, "surface_tris.msh", "tris");            // Save mesh to Gmsh

}

int main(int argc, char *argv[])
{

    if (argc > 1)
    {
        Example1(atof(argv[1]), atoi(argv[2]));
    }

}

```
