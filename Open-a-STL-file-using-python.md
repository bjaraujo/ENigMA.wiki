```python
from ENigMA import ENigMA
 
stl = ENigMA.CStlUtils()

stl.load("part.stl")

print("Number of facets: " + str(stl.stlFile().nbFacets()))
```

