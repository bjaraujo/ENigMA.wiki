
### Merge two meshes and saving merged mesh in Gmsh format ###

```
from ENigMA import ENigMA

posGmsh = ENigMA.CPosGmsh()
 
pdeField1 = ENigMA.CPdeField()
pdeField2 = ENigMA.CPdeField()

posGmsh.load(pdeField1, "mesh1.msh")
posGmsh.load(pdeField2, "mesh2.msh")

pdeField1.mesh().addMesh(pdeField2.mesh())
pdeField1.mesh().mergeNodes(1E-6)

posGmsh.save(pdeField1, "mesh_merged.msh", "tris")
```
