### Searching points using a hash grid in python ###

```
import random
from ENigMA import ENigMA

hashGrid = ENigMA.CGeoHashGridDouble()

for i in range(1000):
    x = random.random()
    y = random.random()
    z = random.random()
    
    #print(x, y, z)
    
    coord = ENigMA.CGeoCoordinateDouble(x, y, z)
    hashGrid.addGeometricObject(i, coord)

hashGrid.build()

ids = ENigMA.StdVectorInt()
coord = ENigMA.CGeoCoordinateDouble(0.5, 0.5, 0.5)
hashGrid.find(ids, coord, 0.1)

for id in ids:
    print(id)

print('Done.')
```
