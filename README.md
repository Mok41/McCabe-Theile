# McCabe-Thiele Solver

Binary distillation column design tool using the McCabe-Thiele graphical method.
Computes theoretical stages, feed stage location, and stage compositions.
Optionally plots the full diagram.

C++ (header-only, for sim engine integration) and Python (with matplotlib plotting).

---

## Input

```
McCabeTheile(float alpha, float xD, float xB, float zF, float q, float R)
```

| Param   | Type   | Constraint          |
|---------|--------|---------------------|
| `alpha` | double | > 1.0               |
| `xD`    | double | 0.0–1.0, must be > xB |
| `xB`    | double | 0.0–1.0             |
| `zF`    | double | 0.0–1.0             |
| `q`     | double | any (1=sat liq, 0=sat vap) |
| `R`     | double | > 0, must be > R_min |

## Output

**Python:**
```
Result = dict(int num_stages, int feed_stage, float R_min, list stages, tuple intersection)
```

**C++:**
```
mct::Result { int num_stages, int feed_stage, double R_min, vector<pair<double,double>> stages }
```

---

## Usage

### Python

```python
from mccabe_thiele import McCabeTheile

mt = McCabeTheile(alpha=2.5, xD=0.90, xB=0.10, zF=0.50, q=1.0, R=2.0)
r = mt.solve()

print(r["num_stages"])   # 8
print(r["feed_stage"])   # 4
print(r["R_min"])        # 0.8667

mt.plot()                # interactive window
mt.plot("output.png")    # save to file
```

### C++

```cpp
#include "mccabe_thiele.h"

mct::Parameters p = {2.5, 0.90, 0.10, 0.50, 1.0, 2.0};
mct::Result r = mct::solve(p);

r.num_stages;  // 8
r.feed_stage;  // 4
r.R_min;       // 0.8667
r.stages;      // [(x, y), ...]
```

### Build (C++)

```bash
g++ -std=c++17 -o main main.cpp
```

---

## Method

```
1. VLE curve        y = αx / (1 + (α-1)x)
2. Rectifying line  y = (R/(R+1))x + xD/(R+1)
3. q-line           y = (q/(q-1))x - zF/(q-1)
4. Intersection     rectifying line ∩ q-line
5. Stripping line   through (xB, xB) and intersection
6. Step stages      from xD down to xB on VLE + operating lines
```

## Assumptions

- Binary mixture
- Constant molal overflow
- Total condenser, partial reboiler
- Constant relative volatility
