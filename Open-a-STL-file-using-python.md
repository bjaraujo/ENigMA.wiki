
### Loading a STL file using python ###

```
from ENigMA import ENigMA
 
stl = ENigMA.CStlUtilsDouble()

stl.load("part.stl")

print("Number of facets: " + str(stl.stlFile().nbFacets()))
```

