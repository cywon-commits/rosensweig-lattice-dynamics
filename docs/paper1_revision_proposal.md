# 논문 I 원고 수정 제안서: μ_r = 10, 유한 깊이, 비선형 상태의 점성, Bloch 점검

- 대상: `cywon-commits/rosensweig-lattice-dynamics`, 브랜치 `paper1-figures`, 커밋 `1e0a78e`,
  파일 `manuscript/main.tex`. 아래 줄 번호는 이 커밋 기준입니다.
- 근거: 같은 저장소의 브랜치 `claude/loving-albattani-fp5hcu`(커밋 `859a819`)에 있는 README 절과
  데이터입니다. 항목마다 해당 파일을 적었습니다.
- 원고 수정은 논문 I 스레드에서 일괄 적용합니다. 이 문서는 그 스레드가 이 문서만 보고 작업할
  수 있도록 쓴 것입니다. 제안 문장은 원고의 문체(영어, 짧은 문장, 숫자는 데이터 그대로)에
  맞췄습니다.

## 0. 요약

원고의 주장(깊은 층, 응력 없는 격자에서 c_T ≈ ½, c_L ≈ √3 c_T, 장 무관성, saddle node 근처의
종파 연화)은 그대로 유지됩니다. 고칠 곳은 원고가 "계산하지 않았다" 또는 "도달하지 못했다"고
쓴 네 곳입니다. 그 사이에 결과가 나왔습니다.

| 항목 | 위치 | 원고의 현재 문장 | 새 결과 | 필요도 |
|---|---|---|---|---|
| A | 394–396, 표 I, IV절 | μ_r = 10은 saddle node를 넘지 못해 결과 없음 | saddle node 통과(ε_sn = −0.456), 고정 격자 상부 가지 음속 | 필수 |
| B | 374–378 | 탄성상수를 에너지 2차 미분으로 구함 | μ_r = 10에는 Hellmann-Feynman 응력이 필요 | A와 함께 필수 |
| C | 734–737, 697 | 유한 깊이는 계산하지 않음 | 장 무관성은 유지, c_L/c_T는 √3 아래로 | 필수 |
| D | 682–683, 715–716 | 점성은 장난감 모형에서만 검증 | 비선형 DN 상태에서 풂: onset 근처 O(R), 높은 원뿔에서 어긋남 | 필수 |
| E | 741–743 | 큰 투자율에서 안정 가지에 도달하지 못함 | A로 해소 | A와 함께 필수 |
| F | 749–756 | 안정성은 μ_r = 2의 띠만 | μ_r = 3의 M, K점 ω² > 0 | 권장 |
| G | 929–932 | BEM 음속은 정역학으로만 | μ_r = 3 Bloch 고유값이 정역학과 0.1 % 안 | 권장 |
| H | 758–763 | 열린 문제 세 가지 | μ_r = 10 관련 한 줄 추가 가능 | 선택 |

바꾸지 않을 곳은 I절, 적용 순서와 그림은 J절에 있습니다.

---

## A. μ_r = 10: 범위 문장, 표 I, IV절 (필수)

**근거.** README "Boundary-element DN" 절의 μ_r = 10 문단과 HF 표;
`data/bem_branch_mu10_n20_p2.2.npz`, `data/bem_branch_mu10_n20_p2.6.npz`,
`data/bem_speeds_mu10_hf.npz`(표, `kp = 1.0`, `method = hf`).

**결과.**
- 하부 가지의 꼭대기는 거의 원뿔이 됩니다(곡률 반경 ~0.02/k_c). 상태를 꼭대기 쪽으로 조밀한
  메시로 옮겨(P2 보간) saddle node를 넘었습니다.
  - ε_sn = −0.4558, R_sn = 0.084(k_c ζ_max 2.8), 메시 (n, p) = (20, 2.2).
  - 메시 점검(ε = −0.357): R = 0.207745 / 0.207691 / 0.207721, (16, 2.2) / (20, 2.2) / (24, 2.4).
- 상부 가지는 ε = 0.21까지 계산했습니다(R 0.617, k_c ζ_max 11.3, 메시 (20, 2.6)).
- 음속은 **k_c에 고정한 격자에서만** 계산했습니다(HF 응력, B절 참고).

| ε | k_c R | c_T | c_L | E_sh'' | 메시 |
|---|---|---|---|---|---|
| −0.400 | 0.168 | 0.356 | 0.279 | 0.147 | (20, 2.2) |
| −0.302 | 0.253 | 0.374 | 0.519 | 0.254 | (16 / 20 / 24, 2.2) |
| −0.201 | 0.330 | 0.375 | 0.569 | 0.364 | (20, 2.2) |
| −0.101 | 0.403 | 0.365 | 0.576 | 0.473 | (20, 2.6) |
| 0.002 | 0.474 | 0.353 | 0.566 | 0.586 | (20, 2.6) |
| 0.200 | 0.609 | 0.325 | 0.521 | 0.807 | (20, 2.6) |

- E_sh'' 메시 점검: ε = −0.302에서 0.25486 / 0.25483 / 0.25430(n = 16 / 20 / 24),
  ε = 0.200에서 0.80710 / 0.80799((20, 2.6) / (24, 2.4)).

**해석(원고에 넣을 때 주의할 점).**
- μ_r = 10의 고정 격자는 응력 없는 파수에서 멀리 떨어져 있습니다. E'/E''로 어림한 응력 없는
  파수는 k_c의 절반 아래이고, 선형 외삽이 성립하지 않습니다. 그래서 선 전응력(pre-stress)이
  큽니다. 응력 없는 격자의 μ_r = 10 음속은 계산하지 않았습니다.
- 따라서 μ_r = 10은 초록의 "within about 10 %"(응력 없는 격자에 관한 주장)에 들어가지
  않습니다. 고정 격자의 사례로만 제시해야 합니다. μ_r = 3의 고정 격자(c_T 0.405–0.449)와 같은
  경향이 더 강해진 것입니다.
- 원고에 쓸 만한 관찰은 두 가지입니다.
  - c_T는 R이 3.6배 변하는 동안(ε −0.40 → 0.20) 0.325–0.375 안에 머뭅니다. 고정 격자에서도
    장 무관성이 근사적으로 유지됩니다.
  - saddle node 근처(ε = −0.40)에서는 c_L < c_T입니다. 종파 연화가 μ_r = 3보다 더 넓은 장
    범위에 걸칩니다.

**A-1. 394–396행 교체.**

현재:
```latex
We searched $\mu_r=1.3$, $1.5$, $2$, and $3$, from the saddle node of the hexagon branch up to
$\eps=0.2$. For $\mu_r=10$ the saddle node could not be passed with the present meshes, and no
result is reported.
```
제안:
```latex
We searched $\mu_r=1.3$, $1.5$, $2$, and $3$, from the saddle node of the hexagon branch up to
$\eps=0.2$, and $\mu_r=10$ on the lattice pinned at $\kc$. For $\mu_r=10$ the tip of the spike
becomes nearly conical near the saddle node (radius of curvature about $0.02/\kc$), and the
boundary elements pass it only on meshes graded strongly towards the tip
(Appendix~\ref{app:numerics}).
```

**A-2. 표 I에 한 행 추가**(421행, μ_r = 3 고정 격자 행 다음).
```latex
10  & $-0.456$  & pinned & $-0.400$ to $0.200$ & 1 & 0.168--0.609 & 0.356--0.325 & 0.279--0.521 & B \\
```
표 설명의 "Ranges give the first and the last state"에 맞춰 첫 상태와 마지막 상태의 값을
넣었습니다. c_T의 최댓값은 0.375(ε = −0.20)이고 범위의 양 끝이 아닙니다. 그래서 본문
A-3에서 범위를 따로 말합니다.

**A-3. IV절 "Sound speeds"에 문장 추가**(454행 "…traces this to the breathing mode." 다음).
```latex
For $\mu_r=10$, where the subcritical range extends to $\eps_{\rm sn}=-0.456$, the pinned
lattice is far from its stress-free wave number, and the speeds lie well below
Eq.~\eqref{eq:cT}. Still, $c_T$ stays between $0.325$ and $0.375$ while the amplitude grows by a
factor of $3.6$ from $\eps=-0.40$ to $0.20$, and near the saddle node the longitudinal speed
falls below the transverse one ($c_L=0.279$, $c_T=0.356$ at $\eps=-0.40$).
```

**A-4. 그림 2(a)(선택).** μ_r = 10 고정 격자 점을 열린 삼각형으로 넣으려면 k_c R 축이 0.61까지
늘어나야 합니다. 그림이 복잡해지면 표와 본문에만 두는 것으로 충분합니다. 넣는다면
`figures/fig2_sound_speed.py`가 `data/bem_speeds_mu10_hf.npz`의 `table`(열 이름은 `cols`)을
읽으면 됩니다. 그림 설명의 "μ_r = 1.3–3"도 고쳐야 합니다.

---

## B. Methods "Phonons": Hellmann-Feynman 응력 (A와 함께 필수)

**근거.** README "Why not energy differences" 문단, `long_wave_speeds(..., method="hf")`.

**결과.**
- μ_r = 10에서는 전단 곡률 E_sh''를 풀린 전단 상태들의 에너지 2차 차분으로 구하면 수렴하지
  않습니다. ε = −0.302에서 0.249 / 0.228 / 0.222(n = 16 / 20 / 24)로 흘러갑니다.
- 원인: 이산 에너지가 이산 잔차의 정확한 포텐셜이 아닙니다. 꼭대기 섭동에서
  dU/du·v − ⟨g, v⟩가 |g||v|의 약 1.5 %이므로, 에너지에 모양 변화의 1차 오차가 실립니다.
- HF 경로는 절점 모양을 고정한 채 응력 σ = ∂L/∂(strain)을 구하고(L = U + λV, η = 0.002,
  아핀 메시 사상), 풀린 ±δe 상태 사이에서 σ를 한 번 차분합니다. 그러면 모양 오차는 2차로만
  들어갑니다.
- 점검 결과, μ_r = 2, 3의 표는 그대로 둬도 됩니다.
  - μ_r = 2(ε = −0.02): HF c_T = 0.4693 / 0.4695, c_L = 0.7592 / 0.7593(n = 12 / 16).
  - μ_r = 3(ε = 0.204): E_sh'' = 0.3555(HF), 에너지 경로 0.3549.

**374–378행 교체.**

현재:
```latex
cell solver and the boundary elements the speeds are obtained from statics: the elastic constants
from the second derivatives of the energy per area with respect to a dilation and a pure shear
of the cell, with the amplitudes relaxed, and the inertia from the exact kinetic energy of a rigid
translation, $m=\rho\langle\partial_x\zeta_0\,G(\zeta_0)^{-1}\partial_x\zeta_0\rangle$. For the
cell solver both routes are available and are compared in Sec.~\ref{sec:nonlinear}.
```
제안:
```latex
cell solver and the boundary elements the speeds are obtained from statics: the elastic constants
from the second derivatives of the energy per area with respect to a dilation and a pure shear
of the cell, with the amplitudes relaxed, and the inertia from the exact kinetic energy of a rigid
translation, $m=\rho\langle\partial_x\zeta_0\,G(\zeta_0)^{-1}\partial_x\zeta_0\rangle$. For
$\mu_r=10$ the second derivatives are taken as first differences of the stress at fixed nodal
shape between the relaxed strained states (Hellmann-Feynman), because the discretization error
of the energy enters the energy differences at first order in the shape change; for $\mu_r=2$ and
$3$ the two routes agree to $0.2\%$. For the cell solver both routes are available and are
compared in Sec.~\ref{sec:nonlinear}.
```
"두 경로가 0.2 % 안에서 일치"는 μ_r = 3의 E_sh'' 0.3555 대 0.3549(0.17 %)와 μ_r = 2의 음속
비교에서 나온 수치입니다.

**부록 "Boundary elements"(926행 다음)에 추가.**
```latex
For $\mu_r=10$ the state is transferred by $P_2$ interpolation to meshes graded towards the tip,
$(n,p)=(20,2.2)$ through the saddle node and $(20,2.6)$ on the upper branch, where the tip radius
of about $0.009/\kc$ is resolved by about ten rings. At $\eps=-0.357$ the amplitude changes by
$3\times10^{-4}$ in relative terms between $(16,2.2)$, $(20,2.2)$ and $(24,2.4)$, and the shear
curvature at $\eps=-0.302$ by $0.2\%$ between $n=16$, $20$ and $24$.
```

---

## C. 유한 깊이: Discussion "Range of validity"와 "What can be measured" (필수)

**근거.** README "Finite depth (I-4)" 절과 "Finite depth: the longitudinal phonon and the
shallow-water wave" 절; `data/depth_phonons_*.npz`, `scripts/depth_phonons.py`,
`scripts/depth_hybrid.py`.

**결과**(μ_r = 1.5, 매핑 DN, n_max 4; μ_r = 2는 h = 0.7 한 점. h는 1/k_c 단위).

| h | k_c | ε_sn | c_T(응력 없음), ε 두 점 | 선도 공식 예측 | c_L/c_T |
|---|---|---|---|---|---|
| ∞ | 1 | −0.0070 | 0.4932 / 0.4934 (ε 0 / 0.1) | 0.4988 / 0.4933 | 1.710 / 1.720 |
| 2 | 1.0114 | −0.0073 | 0.4948 / 0.5001 (0 / 0.1) | 0.4981 / 0.4930 | 1.690 / 1.619 |
| 0.7 | 1.0587 | −0.0116 | 0.4057 / 0.4096 (0 / 0.05) | 0.3959 / 0.3911 | 1.544 / 1.377 |
| 0.5 | 1.0661 | −0.0147 | 0.3507 / 0.3503 (−0.01 / 0.02) | 0.3433 / 0.3384 | 1.496 / 1.329 |

- 깊이는 G0 = k tanh kh를 통해 c_T를 낮춥니다. 응력 없는 파수에서 선도 공식
  c_T² = L''G0/8이 이를 1–5 % 안에서 설명합니다.
- 가지를 따라 c_T의 변화는 모든 깊이에서 1 % 미만입니다. 장 무관성이 유한 깊이에서도
  유지됩니다.
- c_L/c_T는 √3 아래로 내려가고 장이 커질수록 더 내려갑니다. 얕은 층에서는 작은 q의 Bloch
  스펙트럼에 천수파(평균 수위 파동, 속도 ≈ √(gh))라는 세 번째 종파 음향 가지가 생기고, 이것이
  L 가지를 밀어냅니다.
  - Rayleigh-Ritz 점검: 종파 병진만 쓰면 속도가 √3 c_T입니다(μ_r = 1.5, h 0.5와 0.7에서
    0.3 % 차이).
  - 평균 수위와 진폭까지 넣으면 c_L이 √3 c_T 아래로 떨어진 폭의 75 %(μ_r 1.5, h 0.5)와
    54 %(μ_r 2, h 0.7)를 설명합니다.
  - h = 2에서는 이 결합이 약하고, √3에서 벗어나는 원인이 다릅니다.

**C-1. 734–737행 교체.**

현재:
```latex
In a
layer of finite depth $h$ the hydrodynamic response becomes
$\Gz=k\tanh kh$ and the magnetic term of $L$ depends on $kh$, so that $\kc$ and with it the speeds
of Eq.~\eqref{eq:speeds} acquire a dependence on the field; we have not computed this case.
```
제안:
```latex
In a
layer of finite depth $h$ the hydrodynamic response becomes
$\Gz=k\tanh kh$ and the magnetic term of $L$ depends on $kh$. We have computed this case for
$\mu_r=1.5$ on a non-magnetic bottom down to $\kc h=0.5$. Equation~\eqref{eq:speeds} with
$\Gz=k\tanh kh$ at the stress-free wave number gives $c_T$ to within $1$--$5\%$, and along the
branch $c_T$ changes by less than $1\%$ at every depth, so that the field independence survives.
The ratio $c_L/c_T$ does not: it falls to $1.69$ at $\kc h=2$ and to $1.50$ at $\kc h=0.5$, and
decreases further with the field ($1.33$ at $\kc h=0.5$, $\eps=0.02$). In a shallow layer the
long gravity wave of speed close to $\sqrt{gh}$ is a third acoustic branch, longitudinal like the
$L$ phonon, and it repels the longitudinal phonon; the longitudinal translation alone still has
the speed $\sqrt3\,c_T$.
```
h의 단위는 원고 기호에 맞춰 k_c h로 썼습니다. 위 표의 h는 깊은 층 k_c = 1 단위이고, 얕은 층의
k_c는 1.06 정도로 바뀝니다. 차이가 6 % 안이라 문장의 숫자에는 영향이 작습니다. 엄밀하게 쓰려면
"h = 0.5/k_c^{∞}"로 적습니다.

**C-2. 697행 "Second, c_L/c_T stays close to √3." 보강.**

제안:
```latex
Second, in a deep layer $c_L/c_T$ stays close to $\sqrt3$; in a layer shallower than about the
critical wavelength the long gravity wave lowers it (Sec.~\ref{sec:discussion}, Range of validity).
```
같은 Discussion 안의 뒤 문단을 가리키게 됩니다. 절 번호 대신 "below"로 써도 됩니다.
이 단서는 원고가 인용하는 얕은 실험(3 mm 접시, k_c h ≈ 2)과 관련이 있습니다. Boyer-Falcon
예시(k_c h = 9)에는 영향이 없습니다.

---

## D. 점성: VI절 끝과 Discussion (필수)

**근거.** README "Viscosity (I-5) on the DN states" 절; `rosensweig_ld.viscous`,
`scripts/dn_viscous.py`, `data/dn_viscous_*.npz`.

**방법.** 평평한 층의 임피던스 Z(k, ω)를 Bloch 문제의 각 역격자 벡터 |q + G|에 적용했습니다
(곡면 아래 선형 점성층. 경계층 보정은 O(R)). q = 0.01(Γ–M)의 음향 근을 ν에 따라 따라가며 두
가지와 비교했습니다.
- 보편 방정식(원고 식 universal).
- 1-모드 사영: −mω² + Σ_G |t_G|² ΔZ(|q+G|, ω) + m c² q² = 0. 여기서 m = t^H G^{-1} t는 굽은
  상태에서 병진 모드 t의 질량입니다.

| 상태 | k_c R | 보편식과의 거리 중앙값 / 최대 | 1-모드 사영과의 거리 중앙값 / 최대 |
|---|---|---|---|
| μ_r 1.5, ε −0.0065 (급수) | 0.055 | 0.005 / 0.013 | 2e-4 / 8e-4 |
| μ_r 1.5, ε 0 (급수) | 0.085 | 0.016 / 0.032 | 2e-3 / 0.035 |
| μ_r 2, ε 0.1 (매핑) | 0.256 | 0.15 / 0.60 | 2e-4 / 0.030 |

- onset 근처에서는 보편 법칙이 O(R)로 맞습니다. k_c R = 0.085에서 감쇠가 1.5 % 더 큽니다.
- 높은 원뿔(μ_r 2, ε 0.1)에서는 어긋납니다.
  - 확산 근이 보편값의 0.66배입니다.
  - Q_c 아래의 두 과감쇠 근이 Q = 0.7에서 Ω = −0.18i로 합쳐집니다.
  - Q = 6에서 Ω = 5.13 − 1.86i인데, 보편식은 5.48 − 1.37i입니다.
- 1-모드 사영은 전체 Bloch 근을 1e-3 안에서 재현합니다(최악은 Q = 0.1의 빠른 과감쇠 근에서
  3e-2). 점성 교차는 병진 모드의 질량과 스펙트럼 가중치, 즉 정적 모양만으로 정해집니다.

**D-1. 682–683행 "We have not solved the viscous problem…" 교체.**

현재:
```latex
$4\times10^{-5}$ and a largest distance of $5\times10^{-3}$ at the largest $q$. We have not solved
the viscous problem on the nonlinear states of Sec.~\ref{sec:nonlinear}.
```
제안:
```latex
$4\times10^{-5}$ and a largest distance of $5\times10^{-3}$ at the largest $q$. On the nonlinear
states of the ferrofluid, with the same flat-layer response applied to every plane wave
$|\bm q+\bm G|$, the roots follow Eq.~\eqref{eq:universal} up to corrections of order $\kc R$
(median distance $0.005$ at $\kc R=0.055$ and $0.016$ at $0.085$, $\mu_r=1.5$). On the tall spikes
of $\mu_r=2$ at $\eps=0.1$ ($\kc R=0.26$) they do not: the diffusive root is $0.66$ of
Eq.~\eqref{eq:diff}, and at $Q=6$ the decay rate is $1.86$ instead of $1.37$. There the roots are
reproduced to $10^{-3}$ by replacing, in the derivation of Eq.~\eqref{eq:universal}, the
first-shell inertia by the exact inertia $m$ of the translation mode and the single wave number
$\kc$ by its spectral weights $|t_{\bm G}|^2$; the viscous crossover is then still fixed by the
static shape alone.
```
"1.37"은 Q = 6에서 보편식의 감쇠율(Im Ω = −1.37)이고, "1.86"은 Bloch 근의 감쇠율입니다. 원고의
Ω 정의(ω/(ν k_c²))와 같은 단위입니다.

**D-2. 715–716행 "These numbers use Eq. (universal), which has been tested in the toy model
only." 교체.**

제안:
```latex
These numbers use Eq.~\eqref{eq:universal}, which holds for the ferrofluid hexagons close to
onset (Sec.~\ref{sec:viscous}); for tall spikes the roots depart from it by tens of percent.
```
Boyer-Falcon 예시는 χ = 0.69(μ_r ≈ 1.7)이고 onset 근처를 상정하므로 숫자는 그대로 둡니다.
높은 원뿔에서는 방향이 한쪽으로 정해져 있지 않습니다. 확산 근은 0.66배로 작아지고(확산이
느려짐), Q = 6의 감쇠율은 1.86 대 1.37로 커집니다. 그래서 "어긋남의 크기"만 씁니다.

---

## E. Discussion: 큰 투자율 문장 (A와 함께 필수)

**741–743행 교체.**

현재:
```latex
For
larger permeability the spikes become narrow and our solvers did not reach the stable branch; a
nonlinear magnetization law, which real ferrofluids have, limits the growth of the spikes and
would have to be included there.
```
제안:
```latex
For
larger permeability the spikes become narrow: at $\mu_r=10$ the tip is nearly conical at the
saddle node ($\eps_{\rm sn}=-0.456$), and the stable branch is reached only with meshes graded
towards the tip. A nonlinear magnetization law, which real ferrofluids have, limits the growth
of the spikes and would have to be included for a quantitative comparison there.
```

---

## F. Discussion: 안정성 문장 (권장)

**근거.** README "Bloch modes on the mesh"와 node-motion(ALE) 문단;
`data/bem_bloch_mu3_n16_p1.4_eps-0.003.npz`,
`data/bem_bloch_ale_mu3_n16_p1.4_eps-0.003_r0.1_0.35_tip0.4.npz`.

**결과.** μ_r = 3, ε = −0.003, 고정 격자(BEM Bloch, N = 3072).
- M점의 최저 ω²는 0.021(T), 0.123(L)입니다.
- K점의 최저 ω²는 0.0453이고, 음향 이중항은 0.0787 / 0.0789입니다.
- 모두 양수입니다.

**749–751행 보강.**

현재:
```latex
We have imposed the hexagonal lattice and examined its stability only through the modes
computed here: all pattern bands of $\mu_r=2$ along the path of Fig.~\ref{fig:bands} and all sound
speeds reported are real.
```
제안:
```latex
We have imposed the hexagonal lattice and examined its stability only through the modes
computed here: all pattern bands of $\mu_r=2$ along the path of Fig.~\ref{fig:bands}, the lowest
bands of $\mu_r=3$ at the zone boundary (M and K, boundary elements at $\eps=-0.003$), and all
sound speeds reported are real.
```

**μ_r = 10은 넣지 않기를 권합니다.** 꼭대기 영역을 노드 좌표로 바꾼 BEM Bloch에서 RC 0.5일 때
M, K점의 ω²가 모두 양수가 됐습니다. 하지만 가장 낮은 단일 모드가 RC에 수렴하지 않았습니다
(K: −0.0065 → −0.0014 → +0.0056, RC 0.25 / 0.35 / 0.5). c_L도 수렴하지 않았습니다. 논문에
쓰기에는 아직 이릅니다.

---

## G. 부록 "Cross-checks": BEM Bloch (권장)

**근거.** README "Bloch modes on the mesh" 표; `data/bem_bloch_mu3_n16_p1.4_eps-0.003.npz`,
`data/bem_speeds_mu3_n16_p1.4.npz`.

**결과.** μ_r = 3, ε = −0.003, 고정 격자에서 Bloch 고유값의 기울기를 q = 0.02(Γ–M)에서 잽니다.
c_T, c_L = 0.452, 0.748이고, 정역학 값은 0.4524, 0.7484입니다.
- 이 계산은 Bloch 위상을 넣은 BEM 커널, FE 장력, 트랙션의 연속체 모양 미분을 씁니다.
- 이산 문제는 병진 불변이 아니어서 Goldstone 쌍이 0에서 벗어납니다. 그래서 rank-2 보정을
  씁니다(보정 전 ω² 0.0052 / 0.0053).
- 꼭대기 근처 자유도를 노드 좌표로 둔 독립 구성(ALE)은 0.4517, 0.7515를 줍니다.

**932행 다음에 추가.**
```latex
$\mu_r=3$ at $\eps=-0.003$ on the pinned lattice: boundary-element Bloch eigenvalues at
$q=0.02\,\kc$, with the Bloch phase in the kernels, give $c_T=0.452$, $c_L=0.748$, against
$0.4524$, $0.7484$ from statics.
```
원고의 Methods는 "For the cell solver both routes are available"라고 씁니다. 이 문장을 넣으면
BEM에도 두 경로가 있다고 한 줄 보탤 수 있습니다(372–378행, B절 제안 문장 끝에
"…and for the boundary elements at $\mu_r=3$ (Appendix~\ref{app:numerics})"). 선택 사항입니다.

---

## H. Discussion "Open points" (선택)

A를 넣으면 μ_r = 10에서 생기는 질문을 한 줄 보탤 수 있습니다. 현재 원고의 세 질문은 그대로
둡니다.

**763행 "…treated in a companion paper." 앞에 추가(선택).**
```latex
For $\mu_r=10$ we have computed only the pinned lattice; the stress-free speeds, and whether
$c_T$ returns close to Eq.~\eqref{eq:cT} there, remain to be determined.
```

---

## I. 바꾸지 않을 곳

- **초록.** "three independent solvers"와 "within about 10 % … tenfold range of amplitude"는
  응력 없는 격자에 관한 주장이라 그대로 유효합니다. μ_r = 10(고정 격자)은 이 주장에 들어가지
  않습니다. 초록에 μ_r = 10을 넣지 않기를 권합니다.
- **식 (speeds), (cT), (soft), (universal)과 그 유도.**
- **표 I의 μ_r ≤ 3 행, 그림 2–7의 μ_r ≤ 3 점.** HF 점검으로 μ_r = 2, 3의 에너지 경로 값이
  유지됩니다(B절).
- **"The speeds are not field independent in a strict sense…" 문단(450–454).** A-3은 이 문단
  뒤에 덧붙이는 것이고 기존 문장은 고치지 않습니다.
- **Discussion의 실험 수치(Boyer-Falcon, k_c h = 9).** 깊은 층이고 onset 근처라 C, D의 결과와
  충돌하지 않습니다.
- **논문 II 관련 문장("companion paper").** 논문 II 수정은 `docs/paper2_revision_proposal.md`로
  따로 진행합니다.

## J. 적용 순서와 그림 (논문 I 스레드용)

1. B(Methods)와 E(Discussion)를 먼저 고칩니다. 둘 다 문장 교체뿐입니다.
2. A-1, A-2, A-3을 넣습니다. 표 I의 열 수(9열)는 그대로입니다.
3. C-1, C-2, D-1, D-2를 넣습니다. 새 그림은 필요 없습니다.
4. 권장 항목 F, G와 선택 항목 H, A-4(그림 2)를 결정합니다.
5. 컴파일한 뒤 확인할 것:
   - 표 I이 한 줄 늘어도 같은 쪽에 들어가는지 확인합니다.
   - D-1의 `\eqref{eq:diff}` 참조가 맞는지 확인합니다.
   - `CHANGES.md`에 이 제안서와 근거 커밋(`859a819`)을 적습니다.
6. 숫자는 모두 근거 브랜치의 데이터 파일에서 그대로 옮긴 것입니다. 원고 스레드에서 데이터가
   필요하면 `git fetch origin claude/loving-albattani-fp5hcu`로 가져와 해당 파일을 읽으면
   됩니다.
