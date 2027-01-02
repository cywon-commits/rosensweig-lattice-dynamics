# 논문 I 원고 수정 제안서: μ_r = 10, 유한 깊이, 비선형 상태의 점성, Bloch 점검

- 대상: `cywon-commits/rosensweig-lattice-dynamics`, 브랜치 `paper1-figures`, 커밋 `1e0a78e`,
  파일 `manuscript/main.tex`. 아래 줄 번호는 이 커밋 기준입니다.
- 근거: 같은 저장소의 브랜치 `claude/loving-albattani-fp5hcu`(커밋 `859a819`)에 있는 README 절과
  데이터입니다. 항목마다 해당 파일을 적었습니다.
- 원고 수정은 논문 I 스레드에서 일괄 적용합니다. 이 문서는 그 스레드가 이 문서만 보고 작업할
  수 있도록 쓴 것입니다. 제안 문장은 원고의 문체(영어, 짧은 문장, 숫자는 데이터 그대로)에
  맞췄습니다.
- **검토(2027-01-02, 논문 I 스레드).** 줄 번호와 모든 수치를 원고(`1e0a78e`)와 근거 브랜치의
  데이터 파일에 대조했고, 어긋난 곳을 이 문서에서 고쳤습니다. 고친 내용과 원고 반영 전에
  남은 일은 K절에 있습니다. 원고의 절·표 번호는 조판본 기준입니다(표 II가 음속 표, V절이
  비선형 결정, VII절이 점성).

## 0. 요약

원고의 주장(깊은 층, 응력 없는 격자에서 c_T ≈ ½, c_L ≈ √3 c_T, 장 무관성, saddle node 근처의
종파 연화)은 그대로 유지됩니다. 고칠 곳은 원고가 "계산하지 않았다" 또는 "도달하지 못했다"고
쓴 네 곳입니다. 그 사이에 결과가 나왔습니다.

근거 등급은 원고 작성 가이드의 것입니다. 이 제안서의 결과는 모두 [수치확인]이고, 해석 가운데
[추측]인 것은 항목 안에 따로 표시했습니다.

| 항목 | 위치 | 원고의 현재 문장 | 새 결과 | 필요도 |
|---|---|---|---|---|
| A | 394–396, 표 II, V절 | μ_r = 10은 saddle node를 넘지 못해 결과 없음 | saddle node 통과(ε_sn = −0.456), 고정 격자 상부 가지 음속(풀이 하나, 경로 하나) | 필수 |
| B | 374–378 | 탄성상수를 에너지 2차 미분으로 구함 | μ_r = 10에는 Hellmann–Feynman 응력이 필요 | A와 함께 필수 |
| C | 734–737, 697 | 유한 깊이는 계산하지 않음 | c_T의 장 의존은 1 % 안팎, c_L/c_T는 √3 아래로 | 필수 |
| D | 682–683, 715–716 | 점성은 장난감 모형에서만 검증 | 같은 근사를 비선형 DN 상태에 적용: onset 근처에서는 보편식, 높은 원뿔에서는 감쇠가 약 1.5배 | 필수 |
| E | 741–743 | 큰 투자율에서 안정 가지에 도달하지 못함 | A로 해소 | A와 함께 필수 |
| F | 749–756 | 안정성은 μ_r = 2의 띠만 | μ_r = 3(고정 격자)의 M, K점 ω² > 0 | 권장 |
| G | 929–932 | BEM 음속은 정역학으로만 | μ_r = 3 Bloch 고유값이 정역학과 0.1 % 안 | 권장 |
| H | 758–763 | 열린 문제 세 가지 | μ_r = 10은 고정 격자만 계산했다는 한 줄 | A를 넣으면 권장 |

바꾸지 않을 곳은 I절, 적용 순서와 그림은 J절, 검토 기록은 K절에 있습니다.

---

## A. μ_r = 10: 범위 문장, 표 II, V절 (필수)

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
- μ_r = 10의 고정 격자는 큰 응력을 받고 있습니다. 파수에 대한 에너지의 1차, 2차 미분이 같은
  크기이고(ε = −0.302에서 E' = 0.152, E'' = 0.247), E'/E''로 어림한 응력 없는 파수는 k_c의
  절반 아래라 선형 외삽이 성립하지 않습니다. 응력 없는 격자의 μ_r = 10 음속은 계산하지
  않았습니다.
- 따라서 μ_r = 10은 초록의 "within about 10 %"에 들어가지 않습니다. 원고 V절은 그 주장의
  범위를 "μ_r ≤ 2의 응력 없는 상태와 μ_r = 3의 임계장 상태"로 적고 있습니다. μ_r = 10은 고정
  격자의 사례로만 제시해야 합니다.
- 음속이 선도 공식보다 25–35 % 낮은 **원인은 정해지지 않았습니다**[추측]. 응력 때문일 수도
  있고, 진폭이 커서(k_c R 0.17–0.61) 선도 차수에서 벗어난 것일 수도 있습니다. μ_r = 3,
  ε = −0.003에서는 고정 격자와 응력 없는 격자의 c_T가 0.452와 0.460으로 2 %밖에 다르지
  않으므로, 응력만으로 설명된다고 쓸 근거가 없습니다. 원고 문장에는 인과를 넣지 않습니다.
- 원고에 쓸 만한 관찰은 두 가지입니다.
  - c_T는 R이 3.6배 변하는 동안(ε −0.40 → 0.20) 0.325–0.375 안에 머뭅니다. 강성과 관성이
    함께 변해 상쇄되는 구조가 이 범위에서도 근사적으로 남아 있습니다.
  - saddle node 쪽(ε = −0.40)에서는 c_L < c_T입니다. 종파 연화가 μ_r = 3보다 더 넓은 장
    범위에 걸칩니다.

**이 결과의 한계(원고에 함께 적을 것).**
- μ_r = 10의 음속은 풀이 하나(BEM), 경로 하나(HF 정역학)에서 나온 값입니다. 원고의 다른
  행처럼 두 풀이가 겹치는 곳이 없습니다.
- 독립 점검은 c_T에만 있습니다. ε = −0.302의 BEM Bloch 고유값이 c_T = 0.378–0.391을 주어
  HF 값 0.374와 1–5 % 안에서 맞습니다(꼭대기 영역 처리 RC 0.5 / 0.25). Bloch의 c_L은 RC에
  수렴하지 않아(0.523 / 0.553 / 0.579, HF 0.519) 점검이 되지 못합니다.
- **ε = −0.400 행은 메시 하나((20, 2.2))뿐입니다.** "c_L < c_T"라는 부등식 자체는 에너지 경로의
  (24, 2.4) 값(c_T 0.310, c_L 0.215, `bem_speeds_mu10.npz`)에서도 같으므로 유지됩니다. 하지만
  두 경로의 숫자가 13–23 % 다르므로, 0.279와 0.356을 세 자리로 인용하려면 이 상태에서
  (16, 2.2)나 (24, 2.2)의 HF 값을 한 번 더 구해야 합니다(K절).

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

**A-2. 표 II(`tab:speeds`)에 한 행 추가**(421행, μ_r = 3 고정 격자 행 다음).
```latex
10  & $-0.456$  & pinned & $-0.400$ to $0.200$ & 1 & 0.168--0.609 & 0.356--0.325 & 0.279--0.521 & B \\
```
표 설명의 "Ranges give the first and the last state"에 맞춰 첫 상태와 마지막 상태의 값을
넣었습니다. c_T의 최댓값은 0.375(ε = −0.20)이고 범위의 양 끝이 아닙니다. 그래서 본문
A-3에서 범위를 따로 말합니다.

**A-3. V절 "Sound speeds"에 문장 추가**(454행 "…traces this to the breathing mode." 다음).
```latex
For $\mu_r=10$ the subcritical range extends to $\eps_{\rm sn}=-0.456$, and we have computed the
lattice pinned at $\kc$ only. It is under a large stress: the first and the second derivative of
the energy with respect to the wave number are of the same size. There $c_T$ lies between
$0.325$ and $0.375$, $25$--$35\%$ below Eq.~\eqref{eq:cT}, and stays in this interval while the
amplitude grows by a factor of $3.6$ from $\eps=-0.40$ to $0.20$. Toward the saddle node the
longitudinal speed falls below the transverse one ($c_L=0.279$, $c_T=0.356$ at $\eps=-0.40$).
```
첫 제안문은 "고정 격자가 응력 없는 파수에서 멀어서 음속이 낮다"로 읽혔습니다. 그 인과는
확인되지 않았으므로(위 해석 참고) 두 사실을 나란히 적는 문장으로 바꿨습니다. ε = −0.40의 두
숫자는 메시 점검이 끝난 뒤에 넣습니다.

**A-4. 그림 2(a)(선택).** μ_r = 10 고정 격자 점을 열린 삼각형으로 넣으려면 k_c R 축이 0.61까지
늘어나야 합니다. 그림이 복잡해지면 표와 본문에만 두는 것으로 충분합니다. 넣는다면
`figures/fig2_sound_speed.py`가 `data/bem_speeds_mu10_hf.npz`의 `table`(열 이름은 `cols`)을
읽으면 됩니다. 그림 설명의 "μ_r = 1.3–3"도 고쳐야 합니다. 같은 ε = −0.302가 메시 세 개로 세
행 들어 있으니 한 행만 골라야 합니다.

**A-5. VI절 507–508행(선택).** "from $|\eps_{\rm sn}|=0.003$ at $\mu_r=1.3$ to $0.11$ at
$\mu_r=3$" 뒤에 "and $0.46$ at $\mu_r=10$"을 붙일 수 있습니다.

---

## B. Methods "Phonons": Hellmann–Feynman 응력 (A와 함께 필수)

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
$\mu_r=10$ the second derivatives are taken as first differences of the stress, evaluated at
fixed nodal shape, between the relaxed strained states (Hellmann--Feynman route), because the
second differences of the energy do not converge with the mesh there
(Appendix~\ref{app:numerics}); for $\mu_r=3$ the two routes give the shear curvature within
$0.2\%$. For the cell solver both routes are available and are compared in
Sec.~\ref{sec:nonlinear}.
```
- "0.2 %"는 μ_r = 3, ε = 0.204의 E_sh'' 0.3555(HF) 대 0.3549(에너지)입니다(0.17 %). 음속으로는
  c_T 0.4483 대 0.4478입니다(0.1 %). 첫 제안문의 "μ_r = 2 and 3"에서 μ_r = 2는 뺐습니다.
  근거 브랜치에 μ_r = 2의 HF 값(c_T 0.4693 / 0.4695, c_L 0.7592 / 0.7593, n = 12 / 16)은 있지만
  같은 상태의 에너지 경로 값이 함께 적혀 있지 않아 "두 경로의 일치"로 쓸 수 없습니다. 원고
  표 II의 μ_r = 2 행은 BEM 값이 아니므로 표에는 영향이 없습니다.
- 원인 설명(이산 에너지가 이산 잔차의 정확한 포텐셜이 아님)은 Methods에서 빼고 부록의 수치로
  옮겼습니다. 본문에는 "수렴하지 않는다"는 사실만 둡니다.
- c_T² = (E_sh'' − k E')/(4m)은 가까운 두 항의 차입니다. μ_r = 10에서 E_sh''의 상대 오차는
  c_T²에서 약 3배로 커집니다(ε = −0.40에서 2.8배, 0.20에서 3.3배). 아래 메시 점검의 0.2 %는
  c_T에서 0.3 %에 해당하고, 표의 c_T 세 값(0.3746 / 0.3748 / 0.3740)과 맞습니다.

**부록 "Boundary elements"(926행 다음)에 추가.**
```latex
For $\mu_r=10$ the state is transferred by $P_2$ interpolation to meshes graded towards the tip,
$(n,p)=(20,2.2)$ through the saddle node and $(20,2.6)$ on the upper branch; at $\eps=0.21$ the
tip radius is about $0.009/\kc$ and is resolved by about ten rings. At $\eps=-0.357$ the
amplitude changes by $3\times10^{-4}$ in relative terms between $(16,2.2)$, $(20,2.2)$ and
$(24,2.4)$. The shear curvature taken from second differences of the energy drifts with the
mesh, $0.249$, $0.228$, $0.222$ for $n=16$, $20$, $24$ at $\eps=-0.302$; taken from the stress
it changes by $0.2\%$, and the two speeds by $0.2\%$. The speeds of $\mu_r=10$ rest on this one
solver and route. Bloch eigenvalues on the same mesh at $\eps=-0.302$ give $c_T$ within
$1$--$5\%$ of the static value, depending on the treatment of the tip; the longitudinal Bloch
speed is not converged.
```
마지막 두 문장은 검토에서 넣었습니다. 원고의 다른 행은 두 풀이가 겹치는 곳에서 비교되어
있으므로, μ_r = 10에 그런 비교가 없다는 점을 부록에 적어야 합니다.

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

- 표의 h는 깊은 층의 1/k_c = √(σ/ρg) 단위입니다. 원고의 `\kc`가 바로 이 값(√(ρg/σ))이므로
  원고에서는 "k_c h = 0.5"가 정확한 표기입니다. 표의 k_c 열은 그 깊이에서의 임계 파수이고,
  원고에 쓸 때는 "얕은 층의 임계 파수는 1.07 k_c까지 커진다"로 구분해야 합니다.
- 상태는 응력 없는 격자이고, 분해능은 n_max 4입니다. h = 0.7에서 n_max 5가 c_T를 네 자리까지
  같게 줍니다(0.40577 / 0.40960 대 0.40571 / 0.40957).
- 깊이는 G0 = k tanh kh를 통해 c_T를 낮춥니다. 응력 없는 파수에서 유한 깊이의 L''와 G0를 넣은
  선도 공식 c_T² = L''G0/8이 이를 1–5 % 안에서 설명합니다.
- 유한 깊이에서는 자기 항이 k에 선형이 아니어서 L''가 장에 의존합니다. 이 의존은 약합니다.
  k_c h = 0.5에서 선도 공식의 값은 임계 파수에 고정한 격자에서 0.35072 → 0.35041(ε −0.01 →
  0.02), 즉 d ln c_T/dε = −0.03입니다.
- 가지를 따라 계산한 c_T의 변화는 h = 0.5에서 0.2 %, 0.7에서 1.0 %, 2에서 1.1 %입니다(첫
  제안서의 "모든 깊이에서 1 % 미만"은 h = 2에서 맞지 않아 고쳤습니다). 이 사이에 진폭은 1.6배
  (h 0.5, 0.7)에서 2.4배(h 2) 커집니다. 장 범위가 좁으므로(ε ≤ 0.02–0.1) 원고에는 범위를 함께
  적습니다.
- c_L/c_T는 √3 아래로 내려가고 장이 커질수록 더 내려갑니다. h = 0.5에서 1.50(ε = −0.01),
  1.43(ε = 0), 1.33(ε = 0.02)입니다. 첫 제안문의 "1.50 at k_c h = 0.5"는 ε = −0.01의 값이라
  장을 함께 적도록 고쳤습니다.
- 기구[부분적으로 수치확인]. 유한 깊이에서는 작은 q의 Bloch 스펙트럼에 천수파(평균 수위 파동,
  속도 ≈ √(gh))라는 세 번째 음향 가지가 있고, L 포논과 같은 종파입니다. 계산된 속도는
  h = 0.5에서 0.78, h = 2에서 1.43입니다(√(gh) = 0.71, 1.41).
  - Rayleigh–Ritz 점검은 **임계 파수에 고정한 상태**에서 했습니다(위 표는 응력 없는 상태).
  - 종파 병진, 평균 수위, 진폭의 세 시험 벡터가 c_L이 √3 c_T 아래로 떨어진 폭의 75 %
    (μ_r 1.5, h 0.5)와 54 %(μ_r 2, h 0.7)를 설명합니다. 나머지는 설명되지 않았습니다.
  - "종파 병진만 쓰면 속도가 √3 c_T"는 μ_r = 1.5의 h = 0.5, 0.7에서만 성립합니다(0.3–0.6 %
    차이). μ_r = 2, h = 0.7과 μ_r = 1.5, h = 2(ε = 0.1)에서는 병진만의 속도가 √3 c_T보다
    10 % 높습니다. 일반적인 문장으로 쓸 수 없어 제안문에서 뺐습니다.
  - h = 2에서는 평균 수위와의 결합이 약하고(0.92 → 0.90), √3에서 벗어나는 원인은 정해지지
    않았습니다.
- `depth_phonons_mu1.5_h0.5_n4.npz`의 고정 격자 열에서 ε = −0.01의 c_L이 0.751로 이웃 값(0.50)과
  동떨어져 있습니다. 천수파 가지를 잘못 집은 것으로 보입니다. 제안문에는 쓰이지 않지만 이 열을
  쓰게 되면 먼저 고쳐야 합니다.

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
$\Gz=k\tanh kh$ and the magnetic term of $L$ depends on $kh$, so that $L''$ and with it the
speeds of Eq.~\eqref{eq:speeds} acquire a dependence on the field. We find this dependence weak.
For $\mu_r=1.5$ on a non-magnetic bottom we have computed $\kc h=2$, $0.7$, and $0.5$, where the
critical wave number rises to $1.07\,\kc$. The depth lowers the transverse speed, to $0.35$ at
$\kc h=0.5$, and Eq.~\eqref{eq:speeds} with the $L''$ and $\Gz$ of the layer at the stress-free
wave number gives it to within $1$--$5\%$. Along the branch, up to $\eps=0.02$--$0.1$, the
amplitude grows by a factor of $1.6$--$2.4$ and $c_T$ changes by $1\%$ or less. The ratio
$c_L/c_T$ is not preserved: at $\kc h=2$ it is $1.69$ at the critical field and $1.62$ at
$\eps=0.1$, and at $\kc h=0.5$ it falls from $1.50$ to $1.33$ between $\eps=-0.01$ and $0.02$.
In a layer of finite depth the long gravity wave, of speed close to $\sqrt{gh}$, is a third
acoustic branch, longitudinal like the $L$ phonon. For $\kc h\le0.7$ a variational estimate
with three modes, the longitudinal translation, the mean level, and the amplitude, accounts for
half to three quarters of the reduction of $c_L$; at $\kc h=2$ this coupling is weak and the
origin of the reduction is open.
```
검토에서 바꾼 점은 네 가지입니다.
- 원고의 "L''가 장에 의존한다"는 문장은 옳으므로 남기고, 그 크기를 이어서 적었습니다.
- "less than 1 % at every depth"를 데이터에 맞춰 "1 % or less"로 고치고 장과 진폭의 범위를
  넣었습니다.
- c_L/c_T 값마다 장을 적었습니다.
- 천수파가 종파 포논을 "밀어낸다"는 단정과 "병진만으로는 √3 c_T"라는 문장을 빼고, 세 모드
  어림이 설명하는 몫과 설명하지 못하는 경우를 적었습니다.

**C-2. 697행 "Second, c_L/c_T stays close to √3." 보강.**

제안:
```latex
Second, in a deep layer $c_L/c_T$ stays close to $\sqrt3$; for $\kc h\lesssim2$ it is lower and
depends on the field (see Range of validity below).
```
첫 제안문의 "shallower than about the critical wavelength"는 h < 2π/k_c를 뜻하는데, 계산한
깊이는 k_c h = 2, 0.7, 0.5뿐이고 2와 ∞ 사이의 자료가 없습니다. 계산한 범위로 고쳤습니다.
원고가 인용하는 3 mm 접시 실험이 이 범위에 드는지는 그 논문의 임계 파장으로 확인해야 하므로
원고에는 적지 않습니다. Boyer–Falcon 예시(k_c h = 9)에는 영향이 없습니다.

**C-3. 738–740행(선택).** 원고는 얇은 층에서 이력 구간이 넓어진다는 점을 문헌으로만
뒷받침합니다. 같은 경향이 이 계산에도 있습니다. μ_r = 1.5에서 ε_sn이 −0.0070(깊은 층),
−0.0073(k_c h = 2), −0.0116(0.7), −0.0147(0.5)입니다. "Thin layers also enlarge the
hysteresis" 뒤에 다음을 붙일 수 있습니다.
```latex
in our calculation for $\mu_r=1.5$ the saddle node moves from $\eps_{\rm sn}=-0.0070$ in the
deep layer to $-0.0147$ at $\kc h=0.5$;
```

---

## D. 점성: VII절 끝과 Discussion (필수)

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

- 세 상태 모두 **k_c에 고정한 격자**입니다(데이터 파일의 note). 거리는 Ω 평면의 절대 거리
  |ΔΩ|이고, 상태마다 근 24개(두 가지, Q = 0.1–6)입니다.
- 이 계산이 다루는 것은 원고 VII절이 말한 두 근사 가운데 **첫째(첫 껍질 축약)뿐**입니다.
  둘째 근사, 곧 굽은 표면 아래의 흐름에 평평한 층의 점성 응답을 쓰는 것은 여기서도 그대로
  씁니다. 따라서 "비선형 상태에서 점성 문제를 풀었다"가 아니라 "같은 근사를 비선형 상태에
  적용했다"로 써야 합니다. 높은 원뿔(기울기가 작지 않음)에서는 이 근사 자체의 오차를 모릅니다.
- onset 근처에서는 보편식이 맞습니다. k_c R = 0.085에서 감쇠가 1.5 % 더 큽니다. 거리의 중앙값은
  R이 1.5배 커질 때 3배 커지므로(0.005 → 0.016) 보정이 R에 선형이라고 쓸 근거는 없습니다.
  첫 제안서의 "O(R)"를 뺐습니다.
- 높은 원뿔(μ_r 2, ε 0.1)에서는 감쇠가 한 방향으로, 더 강해집니다.
  - 확산 근이 보편값의 0.66배입니다(확산 계수가 작다 = 마찰이 크다).
  - Q = 0.9에서 근이 아직 과감쇠입니다(Ω = −0.33i). 보편식의 교차는 Q_c = 0.7625이고
    Q = 0.9에서는 이미 전파합니다(0.30 − 0.56i). 교차가 Q = 0.9와 1.5 사이로 올라갔습니다.
  - Q = 6에서 Ω = 5.13 − 1.86i인데, 보편식은 5.48 − 1.37i입니다(감쇠율 1.35배).
  - 첫 제안서의 "두 과감쇠 근이 Q = 0.7에서 Ω = −0.18i로 합쳐진다"는 뺐습니다. 데이터의
    Q = 0.7 두 행은 같은 근(−0.1806i)이 두 번 적힌 것입니다. 빠른 근은 Q = 0.5에서 −0.98i에
    있어 Q = 0.7에 −0.18i로 올 수 없고, 근 추적이 느린 근으로 넘어간 것으로 보입니다.
- **검토에서 한 점검.** 보편식에서 점성률 νk_c²를 a배로 바꾸고(Ω → Ω/a, Q → Q/a) a를 확산
  근에서 정하면 a = 1.49입니다. 그러면 24개 근과의 거리 중앙값이 0.147에서 0.031로 줄고,
  교차는 Q = 1.14로 예측되어 위 관찰과 맞습니다. 확산 근과 전파 근은 0.09 안에서 맞고, 빠른
  과감쇠 근(−0.99i 대 −1.36i)은 맞지 않습니다. 즉 높은 원뿔의 어긋남은 대부분 "유효 점성률이
  1.5배"로 요약됩니다. 병진 모드의 고조파가 더 큰 파수에서 유체를 움직이고, 점성률이 νk²이기
  때문입니다. 같은 점검에서 μ_r = 1.5의 두 상태는 a = 0.99, 1.00입니다.
- 1-모드 사영은 전체 Bloch 근을 중앙값 2e-4, 최대 3e-2 안에서 재현합니다(최대는 Q = 0.1의
  빠른 과감쇠 근). 점성 교차는 병진 모드의 질량과 스펙트럼 가중치, 즉 정적 모양만으로
  정해집니다. 다만 μ_r = 1.5, ε = 0에서는 중앙값이 2e-3으로 열 배 큽니다.

**D-1. 682–683행 "We have not solved the viscous problem…" 교체.**

현재:
```latex
$4\times10^{-5}$ and a largest distance of $5\times10^{-3}$ at the largest $q$. We have not solved
the viscous problem on the nonlinear states of Sec.~\ref{sec:nonlinear}.
```
제안:
```latex
$4\times10^{-5}$ and a largest distance of $5\times10^{-3}$ at the largest $q$. The first of the
two steps can be tested on the ferrofluid as well. We have applied the same flat-layer response
to every plane wave $|\bm q+\bm G|$ of the nonlinear states on the lattice pinned at $\kc$, with
their exact inertia and elasticity. Close to onset the roots stay on Eq.~\eqref{eq:universal}:
the median distance is $0.005$ at $\kc R=0.055$ and $0.016$ at $0.085$ ($\mu_r=1.5$), where the
decay rate is $1.5\%$ larger. For the tall spikes of $\mu_r=2$ at $\eps=0.1$ ($\kc R=0.26$) the
damping is stronger: the diffusion constant is $0.66$ of Eq.~\eqref{eq:diff}, the roots are still
overdamped at $Q=0.9$, and at $Q=6$ the decay rate is $1.86\,\nu\kc^2$ instead of $1.37\,\nu\kc^2$.
The diffusive and the propagating roots then follow Eq.~\eqref{eq:universal} with $\nu\kc^2$
replaced by $1.5\,\nu\kc^2$ (distances below $0.09$): the harmonics of the spike move fluid at
wave numbers above $\kc$, where the viscous rate $\nu k^2$ is larger. All roots are reproduced,
with a median distance of $2\times10^{-4}$, by one equation for the translation mode, in which
the flat-layer response is summed over its plane waves with weights $|t_{\bm G}|^2$ and the
inertia is its exact inertia $m$; within the flat-layer response the viscous crossover is thus
fixed by the static shape alone. The error of that response for tall spikes is not known.
```
- "1.37"은 Q = 6에서 보편식의 감쇠율(Im Ω = −1.37)이고 "1.86"은 Bloch 근의 감쇠율입니다. 원고의
  Ω 정의(ω/(ν k_c²))에 맞춰 단위 νk_c²를 붙였습니다.
- "1.5 νk_c²" 문장은 이 검토에서 한 점검(위)에 근거합니다. 저장소에 스크립트로 남기지
  않았으므로, 넣으려면 `scripts/dn_viscous.py`에 이 비교를 추가한 뒤에 넣습니다(K절). 빼더라도
  나머지 문장은 성립합니다.
- 원고의 바로 앞 문장("Equation (universal) rests on two steps …")과 이어지도록 "the first of
  the two steps"로 시작했습니다.

**D-2. 715–716행 "These numbers use Eq. (universal), which has been tested in the toy model
only." 교체.**

제안:
```latex
These numbers use Eq.~\eqref{eq:universal}, which we find to hold for ferrofluid hexagons of
small amplitude (Sec.~\ref{sec:viscous}); for tall spikes the damping is stronger, by a factor
of about $1.5$ at $\kc R=0.26$, and $q_c$ is larger by the same factor.
```
- Boyer–Falcon 예시는 χ = 0.69(μ_r ≈ 1.7)이고 작은 진폭을 상정하므로 숫자는 그대로 둡니다.
- 첫 제안서는 "방향이 한쪽으로 정해져 있지 않다"고 보고 어긋남의 크기만 썼습니다. 검토 결과
  방향은 하나입니다. 확산 계수가 0.66배인 것(1/0.66 = 1.5)과 Q = 6의 감쇠율이 1.35배인 것은
  둘 다 마찰이 더 크다는 뜻입니다. 그래서 방향과 크기를 함께 적었습니다.
- "q_c가 같은 배수로 커진다"는 위 점검(a = 1.49, 교차 Q = 1.14)과 데이터(교차가 Q = 0.9와
  1.5 사이)에 근거합니다. 교차 위치를 직접 구한 것은 아니므로, 조심스럽게 쓰려면 이 절을
  빼고 "the damping is stronger, by a factor of about $1.5$ at $\kc R=0.26$"에서 끝냅니다.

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
- M점의 가장 낮은 세 ω²는 0.021(T), 0.052, 0.123(L)입니다(첫 파일).
- K점의 최저 ω²는 0.045이고, 음향 이중항은 0.0789 / 0.0797(첫 파일), 0.0787 / 0.0789(둘째
  파일, ALE)입니다.
- 모두 양수이고 허수부는 1e-10 이하입니다.
- 점 두 개(M, K)와 상태 하나, 고정 격자에 관한 결과입니다. 원고 문장도 그 범위로만 씁니다.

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
bands of $\mu_r=3$ at the points M and K of the zone boundary (boundary elements, pinned lattice
at $\eps=-0.003$), and all sound speeds reported are real.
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

## H. Discussion "Open points" (A를 넣으면 권장)

A를 넣으면 μ_r = 10은 고정 격자만 계산했다는 점이 본문에 한 번, 열린 문제에 한 번 나와야
합니다. 현재 원고의 세 질문은 그대로 둡니다. 문장 첫머리 "Three questions"는 "Four"로 고치거나
아래 문장을 별도 문장으로 둡니다(아래는 별도 문장).

**763행 "…treated in a companion paper." 앞에 추가.**
```latex
For $\mu_r=10$ we have computed only the pinned lattice; the stress-free speeds, and whether
$c_T$ returns close to Eq.~\eqref{eq:cT} there, remain to be determined.
```

---

## I. 바꾸지 않을 곳

- **초록의 음속 문장.** "three independent solvers"와 "within about 10 % … tenfold range of
  amplitude"는 V절이 범위를 정한 주장(μ_r ≤ 2의 응력 없는 상태와 μ_r = 3의 임계장 상태)이라
  그대로 유효합니다. μ_r = 10(고정 격자)은 이 주장에 들어가지 않습니다. 초록에 μ_r = 10을 넣지
  않기를 권합니다.
- **초록과 결론의 점성 문장은 저자 결정이 필요합니다.** 초록은 "With viscosity all acoustic
  branches obey one parameter-free equation", 결론은 "the phonons follow a single parameter-free
  equation"이라고 씁니다. D의 결과로 이 식은 작은 진폭에서만 확인됩니다. 음속 문장에는 "at
  leading order"가 붙어 있으나 점성 문장에는 없습니다. 선택지는 (가) 그대로 두고 VII절과
  Discussion의 단서에 맡기거나, (나) 초록에 "at leading order" 또는 "for small amplitude"를
  넣는 것입니다. 핵심 문장 수준의 변경이므로 이 제안서에서는 정하지 않습니다.
- **식 (speeds), (cT), (soft), (universal)과 그 유도.**
- **표 II의 μ_r ≤ 3 행, 그림 2–7의 μ_r ≤ 3 점.** HF 점검으로 μ_r = 3의 에너지 경로 값이
  유지됩니다(B절). 표 II의 μ_r = 2 행은 BEM 값이 아닙니다.
- **"The speeds are not field independent in a strict sense…" 문단(450–454).** A-3은 이 문단
  뒤에 덧붙이는 것이고 기존 문장은 고치지 않습니다.
- **Discussion의 실험 수치(Boyer–Falcon, k_c h = 9).** 깊은 층이고 onset 근처라 C, D의 결과와
  충돌하지 않습니다.
- **논문 II 관련 문장("companion paper").** 논문 II 수정은 `docs/paper2_revision_proposal.md`로
  따로 진행합니다.

## J. 적용 순서와 그림 (논문 I 스레드용)

1. B(Methods)와 E(Discussion)를 먼저 고칩니다. 둘 다 문장 교체뿐입니다.
2. A-1, A-2, A-3을 넣습니다. 표 II의 열 수(9열)는 그대로입니다. ε = −0.40의 숫자는 K절의
   메시 점검 뒤에 넣습니다.
3. C-1, C-2, D-1, D-2를 넣습니다. 새 그림은 필요 없습니다.
4. 권장 항목 F, G, H와 선택 항목 A-4(그림 2), A-5, C-3을 결정합니다.
5. 컴파일한 뒤 확인할 것:
   - 표 II가 한 줄 늘어도 같은 쪽에 들어가는지 확인합니다.
   - D-1의 `\eqref{eq:diff}`, B의 `Appendix~\ref{app:numerics}` 참조가 맞는지 확인합니다.
   - C-1과 D-1은 각각 열 줄 안팎이 늘어납니다. 쪽 수(현재 13쪽)와 그림·표의 위치를 다시
     봅니다.
   - `CHANGES.md`에 이 제안서와 근거 커밋(`859a819`)을 적고, `outline.md`의 주장 표에서 점성
     주장(근거가 "장난감 모형"에서 "작은 진폭의 자성유체 상태"로 바뀜)과 범위 항목(유한 깊이,
     μ_r = 10)을 고칩니다.
   - 근거 데이터(`bem_speeds_mu10_hf.npz`, `depth_phonons_*.npz`, `dn_viscous_*.npz`,
     `bem_bloch_*mu3*.npz`)를 `paper1-figures`의 `data/`로 가져옵니다.
6. 숫자는 모두 근거 브랜치의 데이터 파일에서 그대로 옮긴 것입니다. 원고 스레드에서 데이터가
   필요하면 `git fetch origin claude/loving-albattani-fp5hcu`로 가져와 해당 파일을 읽으면
   됩니다.

## K. 검토 기록 (2027-01-02, 논문 I 스레드)

**대조한 것.**
- 줄 번호 전부: 원고 `1e0a78e`와 일치합니다.
- A, B의 수치: `bem_speeds_mu10_hf.npz`, `bem_branch_mu10_n20_p2.2.npz`, `bem_speeds_mu10.npz`,
  `bem_speeds_mu3_n16_p1.4.npz`와 일치합니다.
- C의 수치: `depth_phonons_mu1.5_*.npz`, `depth_hybrid_*.npz`와 일치합니다. 다만 아래 고친 곳이
  있습니다.
- D의 수치: `dn_viscous_*.npz`에서 거리의 중앙값과 최댓값을 다시 계산해 일치를 확인했습니다.
- F, G의 수치: `bem_bloch_mu3_n16_p1.4_eps-0.003.npz`, `bem_bloch_ale_mu3_*.npz`와 일치합니다.

**고친 것.**

| 곳 | 첫 제안서 | 고친 내용 | 이유 |
|---|---|---|---|
| 전체 | 표 I, IV절, VI절 | 표 II, V절, VII절 | 조판본의 번호 |
| A-3 | 응력 없는 파수에서 멀어서 음속이 낮다 | 두 사실을 나란히 적음 | 인과는 확인되지 않음(μ_r = 3에서는 그 차이가 2 %) |
| A, B 부록 | 한계 언급 없음 | 풀이 하나·경로 하나, Bloch는 c_T만 1–5 % 확인 | 원고의 다른 행은 교차 검증됨 |
| B | μ_r = 2, 3에서 두 경로가 0.2 % 일치 | μ_r = 3만 | μ_r = 2는 에너지 경로 값이 함께 없음 |
| B | 원인 설명을 Methods에 | 부록의 수치로 | 본문은 의존 관계, 수치는 부록 |
| C-1 | c_T 변화 1 % 미만(모든 깊이) | 1 % 이하, 범위 명시 | h = 2에서 1.1 % |
| C-1 | c_L/c_T 1.50 (k_c h = 0.5) | 장을 함께 적음 | ε = −0.01의 값. ε = 0에서는 1.43 |
| C-1 | 천수파가 종파를 밀어낸다, 병진만으로는 √3 c_T | 세 모드 어림이 설명하는 몫만 | 54–75 %만 설명. 병진만의 속도는 두 경우에 10 % 높음 |
| C-1 | L''의 장 의존 문장 삭제 | 유지하고 크기를 적음 | 원고 문장이 옳음 |
| C-2 | 임계 파장보다 얕으면 | k_c h ≲ 2 | 계산한 깊이만 |
| D | 비선형 상태에서 점성 문제를 풂 | 같은 평평한 층 근사를 적용 | 둘째 근사는 시험되지 않음 |
| D | 보정이 O(R) | 삭제 | 두 점에서 R보다 빠르게 커짐 |
| D | 두 과감쇠 근이 Q = 0.7에서 합쳐짐 | 삭제, "Q = 0.9에서도 과감쇠"로 | 같은 근이 두 번 적힌 행 |
| D-2 | 방향이 정해지지 않아 크기만 | 감쇠가 약 1.5배 강함 | 확산 계수 0.66배와 감쇠율 1.35배는 같은 방향 |
| F | K점 수치의 출처가 섞임 | 파일별로 적음 | 두 파일의 값이 조금 다름 |

**원고 반영(2027-01-02. 자세한 기록은 `manuscript/CHANGES.md` 여섯째 항목).**
1. μ_r = 10, ε = −0.400의 메시 점검을 마쳤습니다. (16, 2.2)에서 c_T 0.3551, c_L 0.2800,
   E_sh'' 0.1472이고 (20, 2.2)는 0.3561, 0.2793, 0.1474입니다. 두 음속 모두 0.3 % 안에서
   같습니다(`scripts/bem_speed_mesh_check.py`, `data/bem_speed_mesh_check_mu10_eps-0.4.jsonl`).
   (24, 2.2)는 오래 걸려 중단했습니다.
2. D-1의 "1.5 νk_c²"는 맞춤값 대신 식으로 바꿔 넣었습니다. 1-모드 방정식에서 ΔZ가 ω → 0이면
   −2iρνkω, ω → ∞이면 −4iρνkω이므로 두 극한 모두 보편식의 νk_c²를 aνk_c²로 바꾼 것이 됩니다.
   a = (ρ/(m k_c²)) Σ|G||t_G|². 값은 k_c R = 0.055, 0.085, 0.256에서 1.006, 1.026, 1.505입니다.
   μ_r = 1.5의 a를 위 D절에서 0.99, 1.00으로 적은 것은 확산 근에 맞춘 어림이고, 이 값으로
   대체합니다.
3. 교차점은 1-모드 방정식에서 직접 구했습니다. Q_c = 0.769, 0.782, 1.068입니다. μ_r = 2에서 1.40배로,
   a(1.51배)보다 작습니다. 그래서 D-2의 "q_c is larger by the same factor"는 원고에 넣지
   않았습니다(`scripts/viscous_effective_rate.py`, `data/viscous_effective_rate.json`).
4. μ_r = 2, Q = 0.7의 빠른 과감쇠 근은 1-모드 방정식에서 Ω = −0.960i입니다. 데이터 파일의 그
   행은 느린 근이 두 번 적힌 것이 맞습니다.
5. 넣지 않고 저자 결정으로 남긴 것: 초록과 결론의 점성 문장(I절), A-4, A-5, C-3.

**새로 확인이 필요한 문헌 사실.** C-2 첫 제안문의 "3 mm 접시는 k_c h ≈ 2"는 원문에서 임계 파장을
확인하지 않았습니다. 원고에 쓰지 않습니다.

