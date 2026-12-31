# 논문 II 원고 수정 제안서: Dirac 질량의 2차 보정

- 대상: `cywon-commits/rosensweig-wave-crystal`, 브랜치 `nonlinear-theta`, 커밋 `97bc96e`,
  파일 `manuscript/main.tex`. 아래 줄 번호는 이 커밋 기준입니다.
- 근거: 이 저장소(`rosensweig-lattice-dynamics`, 브랜치 `claude/loving-albattani-fp5hcu`)의
  - `docs/paper2_dirac_mass.md`(분석 정리);
  - `scripts/kpoint_second_order.py` → `data/kpoint_second_order.json`(O(R) 문제);
  - `scripts/kpoint_ring.py`, `scripts/kpoint_gap.py` → `data/kpoint_ring_*.npz`,
    `data/kpoint_gap_*.npz`(DN 모델).
- 원고 수정은 논문 II 스레드에서 일괄 적용합니다. 이 문서는 그 스레드가 이 문서만 보고 작업할
  수 있도록 쓴 것입니다.

## 0. 요약

원고의 결론은 그대로 유지됩니다. 고칠 곳은 세 군데입니다.
- III절의 경험적 문장("about 95β k_cR")을 닫힌 식으로 바꿉니다.
- VI절의 6파 축소와 연결하는 문장을 넣습니다.
- 독립 풀이기 검증 한 문장과, 측정에 관한 한 문장을 보탭니다.

핵심 결과는 다음과 같습니다. 2차에서 세 자리 고리의 결합은 τ = t + t₂ e^{−iΘ}가 됩니다
(t₂ ∝ R², t₂ < 0, 감김수 −2). 그 결과 다음이 성립합니다.
- Δ_up = 2√3 (t − 2t₂) sin(Θ/3)
- Δ_low = 2√3 (t + 2t₂) sin((π−Θ)/3)
- Θ = 0의 분리는 3(t + t₂)

**기호.** 원고는 6파 축소의 결합에 이미 s_a, s_b를 씁니다. 그래서 정리 문서의 s를 여기서는 t₂로
바꿔 부릅니다.

## A. III절: "95β k_cR" 문장 교체 (필수)

**위치.** 270–276행, "Figure~\ref{fig:bands}(a)--..." 문단의 마지막 문장.

**현재 문장.**
```latex
$\Th=\pi$. The deviation at finite amplitude is linear in $R$ with a slope proportional to
$\beta$ (about $95\beta\,\kc R$ in relative terms); it is the second-order effect of the
magnetic vertex and has opposite signs for the two gaps, so that the relation
$\Delta_{\rm low}(\Th)=\Delta_{\rm up}(\pi-\Th)$, which holds at first order because
$\zeta_0\to-\zeta_0$ is then equivalent to $\Th\to\Th+\pi$, is lost at the next order.
```

**제안 문장.** 앞의 `$\Th=\pi$.`는 그대로 둡니다.
```latex
$\Th=\pi$. The deviation at finite amplitude has a simple origin. At second order two pattern
waves can carry one wave $\bm K_b$ to another, $\bm K_a$; since $\bm G_1+\bm G_2+\bm G_3=0$ the
momentum $\bm K_a-\bm K_b=\bm G_k$ is also $-\bm G_i-\bm G_j$, and this path carries the phase
$\theta_k-\Th$, the winding $-2$ in the language of Sec.~\ref{sec:nonlinear}. The bond of the
ring becomes $t+t_2e^{-i\Th}$ with $t_2\propto R^2$, the levels are
$\lam_n=\lam_0-2|t+t_2e^{-i\Th}|\cos[(\Th+3\arg(t+t_2e^{-i\Th})+2\pi n)/3]$, and to first order
in $t_2$
\begin{equation}
\Delta_{\rm up}=2\sqrt3\,(t-2t_2)\sin\frac{\Th}{3},\qquad
\Delta_{\rm low}=2\sqrt3\,(t+2t_2)\sin\frac{\pi-\Th}{3},
\label{eq:gaps2}
\end{equation}
while the singlet and the doublet at $\Th=0$ are split by $3(t+t_2)$. About $90\%$ of $t_2$ is
the path through the triplet $-2\bm K_a$ of length $2\kappa$, which lies close to the critical
circle (the denominator $\kappa L(\kappa)-2\kappa L(2\kappa)$ is $0.076$ at $\eps=0$); the rest
is the direct second-order term of the kinetic operator acting on the magnetic vertex. At
$\eps=0$, $t_2/R^2=-2.12$, $-5.31$, and $-11.3$ for $\mu_r=1.5$, $2$, and $3$, and $t_2$
vanishes with $\beta$, so that the relative corrections $\mp2|t_2|/t$ of the two gaps are
$88$, $94$, and $97\,\beta\,\kc R$: the second-order effect of the magnetic vertex, with
opposite signs for the two gaps. Equation~\eqref{eq:gaps2} reproduces both gaps of the
first-order problem at $\kc R=0.005$ to within $0.2$--$2\%$, where Eq.~\eqref{eq:gaps} is off
by up to $22\%$. The relation $\Delta_{\rm low}(\Th)=\Delta_{\rm up}(\pi-\Th)$, which holds at
first order because $\zeta_0\to-\zeta_0$ is then equivalent to $\Th\to\Th+\pi$, is lost at this
order, and the lower pair stays degenerate at $\Th=\pi$ because the bond is then real.
```

**확인할 것.**
1. **수치를 논문 II 코드로 다시 계산.** 위 수치는 이 저장소의 `bloch_matrix_hex`(|m|, |n| ≤ 4
   평면파, ε = 0)에서 나왔습니다. 원고의 "first-order problem"(|k| ≤ 1.8 k_c, `wavecrystal`)으로
   같은 양을 다시 계산하고, 차이가 있으면 원고 쪽 값을 씁니다. 다른 기저의 기여는 s_b의 0.2%
   미만이므로 거의 같아야 합니다.
   - 추출법 1(준위): t + t₂ = Θ = 0 분리/3, t − 2t₂ = 작은 Θ에서의 띠틈/(2√3 sin(Θ/3)).
   - 추출법 2(섭동): t₂ = −Σ_b M_{a_i b}M_{b a_j}/(λ_a − λ_b)에 M의 R² 직접항을 더함.
   - 기대값: t/R = 0.2402, 0.3409, 0.4666(식 t는 0.2405, 0.3413, 0.4673).
   - t₂/R² = −2.124(−1.849 경유 + −0.273 직접), −5.313(−4.853 − 0.455),
     −11.30(−10.605 − 0.682).
2. **부호 규약.** 식 (three)는 결합을 −t e^{iθ_ab}로 씁니다. 게이지 θ_ab = Θ/3에서 2차 결합은
   −e^{iΘ/3}(t + t₂ e^{−iΘ})가 되고, 고리 플럭스는 Θ + 3 arg τ입니다. t₂ < 0이면 위 띠틈이
   커집니다(수치로 확인함).
3. **β 의존성**(본문에 넣을 필요는 없음). β = 0.1, 0.2, 1/3, 0.5, 0.818에서
   2|t₂|/t = 81, 89, 94, 97, 100 β k_cR이고, β = 0에서는 0.14 k_cR입니다.
4. **III절 첫 문장 구조.** 이 절은 "Dirac mass at leading order"입니다. 식 (gaps2)를 이 절에
   두는 것이 어색하면, 같은 내용을 VI절 첫 문단 앞의 짧은 소절로 옮겨도 됩니다. 그때는 B와
   합칩니다.
5. **그림 3(a)**(선택). 현재 그림은 1차 문제의 띠틈을 식 (gaps)와 비교합니다. 식 (gaps2)를
   점선으로 덧그리면 R에 따른 편차가 설명됩니다. 그림 스크립트는 논문 II 저장소의 것을 씁니다.

## B. VI절: 6파 축소와의 연결 (필수)

**위치.** 441–451행 문단("Table~\ref{tab:winding} lists the phases ...")의
"...with a phase of the same sign." 바로 뒤, "For $\chi=0.5$ this can be followed analytically"
앞.

**삽입 문장.**
```latex
At small amplitude this mixing is the bond $t_2$ of Eq.~\eqref{eq:gaps2}: the path from
$\bm a_j$ through $\bm b$ to $\bm a_i$ is the product of the bonds $c_-$ and $c_+^*$, of
windings $-1$ and $-1$, and eliminating the second triplet to second order gives back the
ring of Sec.~\ref{sec:mass} with the bond $t+t_2e^{-i\Th}$.
```

**주의.** 이 저장소의 정리 문서 초안은 t₂를 "s_a의 w = −2 경로"라고 썼는데, 이는 틀렸습니다.
- t₂의 약 90%는 b 삼중항을 거치는 경로입니다. 6파 축소에서는 c₋c₊* 곱으로 나타나고, 표 II의
  c± 열(χ = 0.5에서 0.029)에 들어갑니다.
- s_a의 w = −2 부분에 해당하는 것은 나머지 직접항(약 10%)뿐입니다.

c±의 감김수(1, −2)와 c₋ = c₊*에서, a_{i+1} → b_{i+2} → a_i 경로의 위상은 (−Θ/3) + (−Θ/3) =
−2Θ/3입니다. 원고 쪽 규약으로 이 위상을 다시 확인하고 문장의 "windings −1 and −1"을
맞춰 주세요.

**크기 비교**(본문에 넣을지는 선택). χ = 0.5, k_cR = 0.084에서 2|t₂|R/t × 0.0236 ≈ 0.035입니다.
- t₂는 1차 문제의 값을 썼습니다. DN 모델의 t₂를 쓰면 0.040입니다.
- 표 II의 c±와 s_b 기여의 합은 0.034로, 크기가 맞습니다.
- 다만 원고가 이미 같은 문단에서 "second-order operators of the Θ = 0 crystal"로 0.0584–0.0590을
  얻고 있습니다. 그쪽이 정밀한 비교이므로, 고리 식은 작은 R의 해석적 형태로만 소개하고 수치
  비교는 넣지 않기를 권합니다.
- χ = 1(k_cR = 0.16)에서는 고리 추정이 약 6배로 맞지 않습니다. 원고의 "the expansion in the
  amplitude fails" 서술과 일치합니다.

## C. 부록 D "Numerical details": 독립 풀이기 검증 (권장)

**위치.** 842–847행 "\emph{Grid.}" 문단 끝, "...with this limitation." 뒤.

**삽입 문장.**
```latex
An independent solver, a spectral Dirichlet-to-Neumann formulation of the same problem with a
pressure of the same symmetry in place of the template, gives $0.0559$ for $\chi=0.5$ and
$0.157$ for $\chi=1$ at the same lattice constant and field.
```

**확인할 것.**
1. **조건.**
   - 이 저장소 `rosensweig_ld.dn`(spectral DN)과 μ_r = 2의 mapped DN(nmax 5)을 썼습니다.
   - 격자: 원고의 무응력 k*(χ = 0.5: 0.99522, χ = 1: 0.95747; paper I `data/hex_elastic.json`).
   - ε는 솔버가 고정 R에서 정한 값으로 −0.00027(χ = 0.5), −0.00072(χ = 1)입니다. 원고의
     "critical field"와 사실상 같습니다.
   - 진폭: k_cR = 0.0841, 0.164.
   - 기울기는 Θ = 0.032와 0.064 사이에서 잰 것입니다.
2. **해상도.**
   - χ = 0.5: nmax 6. k_p = k_c, nmax 4와 6에서는 0.0574로 같습니다.
   - χ = 1: nmax 4에서 0.162, nmax 5에서 0.157로, 원고 값을 향해 수렴합니다. 키 큰 원뿔이라
     수렴이 느립니다. "0.157"보다 "0.157 (converging from 0.162 at lower resolution)"이 더
     정직할 수 있습니다.
3. **이중항 판별.** χ = 1에서는 이중항이 두 삼중항의 반반 혼합입니다. 원고처럼 위쪽 세 준위
   가운데 겹친 쌍으로 판별했습니다.
4. **인용(결정 필요).** 이 DN 풀이기는 paper I(`hexcell` 풀이기)과 다른 코드이고 아직 출판되지
   않았습니다. `\cite{paperI}`를 붙이면 안 됩니다. 다음 중 하나를 고르세요.
   - 코드와 데이터 저장소를 data availability에 적는다.
   - "to be described elsewhere"로 둔다.
   - 이 문장을 넣지 않는다.

## D. 논의 "What to measure": 분리와 질량 (권장)

**위치.** 694–695행. "...is predicted without a free parameter, by Eq.~\eqref{eq:gaps} at
leading order and by Table~\ref{tab:states} on the nonlinear states." 뒤.

**삽입 문장.**
```latex
The splitting of the singlet and the doublet at $K$ for $\Th=0$ is $3(t+t_2)$, not $3t$
[Eq.~\eqref{eq:gaps2}], so that a coupling inferred from it underestimates the mass, by a
factor $1.7$ on the state $\chi=0.5$; conversely, the splitting at $\Th=0$ and the mass
together determine both bonds.
```

**근거.** χ = 0.5 비선형 상태(μ_r = 1.5, k_cR = 0.0841, 이 저장소 DN, k_p = k_c, 기울기 0.0574)에
고리를 맞춘 값은 t = 0.0362, t₂ = −0.00674입니다.
- (t − 2t₂)/(t + t₂) = 1.69입니다.
- 원고의 격자 k*에서는 Θ = 0 분리 0.0875 → t = 0.0292이고, 0.0292 × 2√3 sin(Θ/3)/Θ = 0.0337로 실제
  0.0559의 1/1.66입니다.
- 원고 코드로 같은 비율을 확인하면 좋습니다. 표 states의 Θ = 0 준위와 기울기 0.0565로
  계산합니다.

## E. 바꾸지 않을 곳

- **초록(32–33행).** "2.4 times larger ... because a second triplet of waves mixes into the Dirac
  doublet with a phase of the same sign"은 그대로 둡니다. t₂가 그 혼합의 2차 형태입니다.
- **서론(86행), 결론(744–747행).** 그대로 둡니다. "At leading order the mass is ..."는 식 (gaps)를
  가리키므로 맞습니다.
- **VI절 첫 문단(422–426행)의 수치(0.0565, 0.155, 0.0236, 0.0638, 2.4).** 독립 계산과 일치합니다
  (χ = 0.5 비율 2.39, χ = 1 비율 2.43).

## F. 적용 순서 (논문 II 스레드용)

1. A-확인 1: `wavecrystal` 1차 문제로 t, t₂를 다시 계산하고, 숫자가 다르면 A의 숫자를 바꿉니다.
2. A, B를 적용합니다. 식 라벨은 `eq:gaps2`이고, `\label{sec:mass}`, `\label{sec:nonlinear}`가
   있는지 확인합니다.
3. C: 인용 방식을 사용자와 정한 뒤 적용하거나 뺍니다.
4. D를 적용합니다.
5. LaTeX을 빌드하고 참조를 확인합니다. 그림 3(a) 점선(A-확인 5)은 선택입니다.
