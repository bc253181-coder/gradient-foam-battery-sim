# 梯度泡沫铝电池模组：散热与抗撞简化模型

比较均质和梯度泡沫铝做电池风冷和缓冲时的差别。包括二维散热模型、二维压溃模型，以及一个可导出 STL 的三维泡沫生成脚本。

*Simplified 2D thermal and crush models of graded aluminium foam for air-cooled battery modules, plus a 3D foam generator (STL). Numerical results only, no experiments.*

![梯度泡沫铝三维模型，颜色越蓝骨架越粗](docs/foam.png)

**[在线查看三维模型](https://bc253181-coder.github.io/gradient-foam-battery-sim/)**，可以拖动旋转和缩放。

> **这些是简化数值模型的结果，不是实验数据。** 适合看趋势和学习，不能直接当作设计依据或实测成果引用。代码由 AI（Claude）编写，使用前请自行核对。

## 主要结果

**散热**（20 Ah 软包电芯，发热 30 W，风量 7 g/s，平均孔隙率 0.80）

| 方案 | 最高温度 | 风阻 |
|---|---|---|
| 空风道 | 54.0 °C | 2 Pa |
| 均质泡沫 | 33.4 °C | 240 Pa |
| 梯度泡沫，外侧密 | 33.4 °C | 205 Pa |

等重的梯度泡沫几乎不改变最高温度，省下的是风阻（约 15%）。

**抗撞**（梯度泡沫外侧密，峰值力和均质泡沫相比，6 组随机泡沫的平均值）

| 每米宽度的撞击能量 | 峰值力变化 | 标准差（百分点） |
|---|---|---|
| 0.8 kJ/m | −32% | 10 |
| 1.5 kJ/m | −19% | 6 |
| 2.2 kJ/m | −5% | 4 |
| 3.0 kJ/m | +14% | 16 |
| 5.0 kJ/m | +35% | 11 |

轻撞时梯度更好，重撞时反而更差。梯度泡沫也被压得更深：0.8 kJ/m 时压入 8.8 mm，均质是 5.4 mm。

## 和论文对照

对照 Wang 等，[Applied Sciences 2022, 12(9), 4628](https://www.mdpi.com/2076-3417/12/9/4628)，10 PPI，孔隙率 0.918，风量 7 g/s：

| 项目 | 本模型 | 论文 |
|---|---|---|
| 平均温度 | 31.6 °C | 31.8 °C |
| 最高温度 | 33.5 °C | 33.3 °C |
| 风阻 | 63 Pa | 61 Pa |
| 电芯内温差 | 4.7 °C | 3.6 °C |

**温差没有对上，比论文高约 30%**，所以温差只能看趋势。压溃模型没有和实验或论文对照过。

## 运行

需要 Python 3 和 gcc。目前只在 Windows 上跑过。

```bash
pip install -r requirements.txt
python thermal.py              # 对照论文，比较几种方案
python sweep.py                # 313 种梯度 × 3 种风量，结果写入 results/sweep.csv
python foam3d.py               # 生成 models/ 里的 STL

gcc -O3 -march=native -fno-math-errno -o crush crush.c -lm
python crush_stats.py --quick  # 1 组泡沫，先试跑
python crush_stats.py          # 6 组泡沫，结果写入 results/crush.csv
```

- 只跑 1 组时，百分比会和上面的 6 组平均值不同，这是正常的。
- Windows 上如果 gcc 装在带空格的路径（例如 `Program Files`），链接时可能报 `cannot find C:/Program`。换到不带空格的路径即可。

## 文件

| 文件 | 内容 |
|---|---|
| `thermal.py` | 二维双温度（骨架和空气）有限体积散热模型 |
| `sweep.py` | 等重梯度的参数扫描 |
| `crush.c` | 压溃求解器：共旋梁、塑性铰、节点接触、圆柱压头 |
| `crush.py`、`crush_stats.py` | 建泡沫网格、多组随机统计。`uni` 均质，`hard` 密侧迎撞，`soft` 疏侧迎撞 |
| `foam3d.py` | 三维 Voronoi 开孔泡沫，按目标孔隙率调整骨架粗细 |
| `models/` | 60 × 30 × 18 mm 梯度泡沫 STL，6391 根骨架 |
| `docs/` | 在线三维模型网页，内含 [three.js](https://threejs.org/)（MIT 许可） |
| `results/` | 上面表格对应的原始结果 |

## 局限

- 散热模型是二维稳态的。换热公式原本适用于孔隙率 0.9 以上，用到 0.68 属于外推。
- 对照论文里电芯厚度有 18.25 mm 和 8 mm 两种写法，这里用 8 mm。
- 压溃模型是平面的，泡沫厚 36 mm，和散热模型的 6 mm 不同，两边的数字不能合在一起当作同一个电池包。
- 没有模拟电芯自身变形、短路和热失控。
- STL 里的骨架互相重叠，没有在切片软件里检查过，打印前要先修复。

## 许可

MIT，见 [LICENSE](LICENSE)。
