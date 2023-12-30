```python
import random
from ENigMA import ENigMA

hashGrid = ENigMA.CGeoHashGrid()

for i in range(1000):
    x = random.random()
    y = random.random()
    z = random.random()
    
    #print(x, y, z)
    
    coord = ENigMA.CGeoCoordinate(x, y, z)
    hashGrid.addGeometricObject(i, coord)

hashGrid.build()

ids = ENigMA.StdVectorI()
coord = ENigMA.CGeoCoordinate(0.5, 0.5, 0.5)
hashGrid.find(ids, coord, 0.1)

for id in ids:
    print(id)

print('Done.')
```
