# newton-lab-analyzer

A small open-source tool for the inclined-track **Newton's second law**
physics lab. From acceleration vs. hanging-mass measurements, it estimates
three unknowns students usually have to extract by hand from a graph:

- cart mass `M`
- incline angle `θ`
- kinetic friction `Ff`

> 牛頓第二定律斜坡實驗分析工具：輸入加速度對懸掛砝碼質量的數據，
> 自動估計滑車質量、軌道傾角與摩擦力。適合高中物理實驗課使用。

## The physics

A cart of mass `M` sits on a track inclined at angle `θ`. A string over a
pulley at the top of the track connects it to a hanging mass `m`.
Taking up the incline as positive:

- cart moving up: `(M + m) a = m g − M g sin θ − Ff`
- cart moving down: `(M + m) a = m g − M g sin θ + Ff`

Note the tension is **not** `m g`, because the hanging mass accelerates too.

On the `a`–`m` graph, the slope gives `M` and extrapolating the upward
and downward branches to `a = 0` gives intercepts `m₊` and `m₋`, whose
midpoint is gravity and whose spacing is friction. This tool fits the
exact rearranged model instead of the `m ≪ M` approximation:

- `m (g − a) = M a + M g sin θ − Ff` (moving down)
- `m (g − a) = M a + M g sin θ + Ff` (moving up)

which is linear in the three unknowns, so one least-squares fit recovers
all of them.

Between `m₋` and `m₊`, static friction can hold the cart still (a "dead
zone"), which is why the intercepts must come from extrapolation, not from
finding where the cart starts moving.

## Usage

Prepare a CSV with one measurement per row:

```csv
mass_kg,acceleration_m_s2,direction
0.020,-0.013,down
0.030,0.029,up
```

`direction` is the direction the cart was moving (`up` or `down`).
Acceleration is signed: positive means accelerating up the incline.

```bash
pip install -e .
newton-lab examples/sample_data.csv
```

Output:

```
Cart mass M      : 0.620 kg
Incline angle    : 2.20 degrees
Friction Ff      : 0.0340 N
Fit R^2 (up/down): 1.0000 / 1.0000
```

Or use it as a library:

```python
from newton_lab import analyze, load_csv

result = analyze(load_csv("examples/sample_data.csv"))
print(result.cart_mass_kg, result.incline_degrees, result.friction_n)
```

## Development

```bash
pip install -e ".[dev]"
pytest
```

## Background

Built by a student in Taiwan for an advanced high-school physics program,
after working through this experiment's pre-lab questions: how one graph
with one slope and two intercepts can determine three unknowns. Issues and
pull requests are welcome — see [CONTRIBUTING.md](CONTRIBUTING.md).

## License

MIT
