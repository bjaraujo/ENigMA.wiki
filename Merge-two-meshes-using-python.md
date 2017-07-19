
### Merge two meshes and saving merged mesh in Gmsh format ###

```
import ENigMA
 
mesh1 = ENigMA.CMshMeshDouble()
mesh2 = ENigMA.CMshMeshDouble()

pdeField = ENigMA.CPdeFieldDouble()
posGmsh = ENigMA.CPosGmshDouble()

posGmsh.load(pdeField, "mesh1.msh")
mesh1 = pdeField.mesh()

posGmsh.load(pdeField, "mesh2.msh")
mesh2 = pdeField.mesh()

mesh1.addMesh(mesh2)

mesh1.mergeNodes(1E-6)

pdeField.setMesh(mesh1)

posGmsh.save(pdeField, "mesh_merged.msh", "tris")
```
