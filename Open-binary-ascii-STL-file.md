
Open binary/ascii STL file

```
import ENigMA
 
stl = ENigMA.CStlUtilsDouble()

stl.load("part.stl")

print "Number of facets: " + str(stl.stlFile().nbFacets())
```

