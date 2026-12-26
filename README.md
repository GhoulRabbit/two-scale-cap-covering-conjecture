# Sharp bounds for the two-scale cap covering conjecture

Zirun Nie · Qiuzhen College, Tsinghua University · Version 1.0, 27 December 2026

[Paper](paper.pdf) · [Source](paper.tex) · [Checksums](SHA256SUMS)

The two-scale cap covering conjecture of Bárány and Reitzner holds in dimensions two and three and fails in every higher dimension. We obtain the exact worst-case order, including the logarithmic factor.

The comparison was proposed by [Bárány and Reitzner](https://www.renyi.hu/~barany/cikkek/121.pdf#page=13). We develop the section argument for [common-cap kernels](https://github.com/GhoulRabbit/half-space-averages-common-cap-kernels/tree/v1.0) to count intersections at different heights. Two sectors of different lengths and curvatures give the matching lower bound.

## Verification

Compile paper.tex with XeLaTeX until the references stabilize. The fonts are Times New Roman and TeX Gyre Termes Math. The paper gives mathematical proofs. This version does not include a Lean formalization.

Run the [numerical and exact arithmetic checks](checks.cjs) with Node.js. The [verification notes](VERIFICATION.md) explain the two integration orders and the scope of the [recorded output](results.json).

## Problem and version links

[Bárány and Steiger, Conjecture 2.3, originating with Bárány and Reitzner](https://people.cs.rutgers.edu/~steiger/comgeo1160-1.pdf#page=4) · [Paper page](https://ghoulrabbit.github.io/two-scale-cap-covering-conjecture/) · [Version 1.0](https://github.com/GhoulRabbit/two-scale-cap-covering-conjecture/tree/v1.0) · [Citation](CITATION.cff)

When does the sum of intersections of two economic cap coverings admit a uniform bound by the coarse covering integrated over the fine wet part? The bound holds even for each coarse cap in dimensions two and three. With coarse volume T the sharp loss is log(1/T) in dimension four. For d ≥ 5 it is T to the power −(d−4)/(2d) times log(1/T) to the power −d/[2(d−2)(d−1)]. For each sufficiently small T the lower bound holds on a single body for every admissible pair of coverings at sufficiently small fine scale.

对粗细两个尺度的经济帽覆盖，交叠体积总和与粗帽覆盖在细尺度湿部上的积分之比，二、三维一致有界，四维最坏为 log(1/T) 量级，五维起为 T^{−(d−4)/(2d)}·log(1/T)^{−d/[2(d−2)(d−1)]} 量级。T 为单位体积下的粗尺度。

Zirun Nie. Sharp bounds for the two-scale cap covering conjecture. Preprint, version 1.0, 27 December 2026. https://github.com/GhoulRabbit/two-scale-cap-covering-conjecture/tree/v1.0
