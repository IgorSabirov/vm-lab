# Нелинейная сферическая эволюция дефекта

Сначала α=0,10, затем 0,23. Время в M⁻¹. Каждый одиночный опыт использует профиль сферы (ε=1,5, ω=0,22331315), исходные данные без внесённой моды или с амплитудой ±0,015 при u(R)=1. Нормальная производная возмущена на (s+iω)δΦ, масса регулярного центра равна нулю. На каждом старте решаются обе связи с K=−3H_bg. В поле полная нелинейность и непрерывный кусочно-параболический потенциал. Основные производственные расчёты используют точный излом. δ=0,015 служит контролем чувствительности. Положительный приборный контроль использует отдельный асимптотически плоский безмассовый импульс, только для проверки обнаружителя горизонта.

Коллективная подготовка в данном сферическом решателе — центральный Q-hole и концентрическое гладкое понижение модуля с центром при Mx=8 и полушириной 2,8 (см. shell). Кольцевой слой в радиальном профиле имеет тот же знак заряда и начальную центральную глубину почти как у первого ядра, его начальная Π=iωΦ. Каждая компонента проверяется отдельно с теми же параметрами. Это взаимодействие двух дефектов заполнения с сохранением вращательной симметрии. Геометрия отдельных пространственных центров требует иной размерности.

## Уравнения и критерий

Синхронные сферические координаты, ds²=−dt²+A²dx²+R²dΩ². Нормальная кривизна и радиус динамические. U=∂tR, Γ=R′/A, L=2Gm=R(1+U²−Γ²), G=α/(8π). Π=∂tΦ, D=Φ′/A, j=−2Re(Π*D), ρ=|Π|²+|D|²+V, pᵣ=|Π|²+|D|²−V. При фиксированном времени и монотонном R гамильтонова связь вместе с импульсной связью даёт линейное уравнение:
    
    ∂R L + αR |∂RΦ|² L = αR² (|Π−U ∂RΦ|² + |∂RΦ|² + V)
    ∂t R = U
    ∂t U = −L/(2R²) − α R pᵣ/2
    ∂t A/A = ∂R U − α R j/(2Γ)
    ∂t Π = (AR²)⁻¹ ∂x[(R²/A) Φ′] − (∂t A/A + 2U/R)Π − ∂V/∂Φ*
    
The metric constraint is integrated from the center at every RK stage with positive square-root Γ; the gauge is usable while R′ and Γ stay positive. No central L constant or lapse fitting. On the seed slice R=x, the CMC momentum constraint fixes U/x=H_bg−α x⁻³∫x³Re(Π*∂xΦ)dx. The global U(1) charge and full mass balance on comoving tubes are independent checks. Finite-volume radial flux for KG, second-order space, RK4, parity at the origin. The far scalar endpoint follows the homogeneous KG equation with the simulated geometry. A boundary displacement and an integrated upper bound on radial coordinate light speed track causally protected samples.

Run `OPENBLAS_NUM_THREADS=1 python run_matrix.py` with Python 3.12, NumPy 2.3.5, SciPy 1.17.0 and g++. The supplied sphere_audit.py is the archived profile/eigenproblem reference. Per-run CSV records full mass L/(2G) for α>0, normal energy and charge flux, pressure work, areal motion of fixed labels, oscillating core, first |Φ|=1 wall, density peak, and radial null expansions through θ±=2(U±Γ)/R. Trapping is tested every integration step; an outer sign transition in U+Γ with negative U−Γ on both sides is required. Finite endpoint Mt=24, flat comparison to Mt=12. Coordinate failure is explicitly recorded; a negative horizon search speaks only for the controlled window. Grid triplet and outer boundary displacement are built into the matrix. The scientific threshold and the physical identification with a ToV vacancy remain open.

The runner separately measures calibration, writes a pre-execution time forecast and runtime receipts, and preserves the full dataset under results/SOURCE_SHA. Technical completion, numerical convergence and scientific acceptance are distinct.

## Free evolution after initial constraints

The first areal-monotone implementation and all of its receipts remain pinned to 1491bd519af873ed49a79ad43ecaca277ab2b359. It stopped early in gravitating runs, and a coordinate failure cannot establish the physical outcome. The subsequent implementation uses the above constraint only on the initial slice. It evolves A, its normal derivative, and B=(1−Γ)/x² alongside b=R/x and c=U/x. In geodesic time the remaining Einstein equations give ∂tΓ=αRj/2 and ∂t²A/A=L/R³+α(pᵣ−ρ−2p⊥)/2. L/R³=(c²+2B−x²B²)/b²; the regular center uses αρ(0)/3. Γ can cross zero. The code measures Γ−R′/A as an independent constraint and retains quasi-local mass and charge balance checks. Gaussian time still has the physical coordinate limit A=0. Additional matched pair/layer comparisons place the second deficit at 6.5 and 10. Metric regularity, resolution and conservation must be assessed before accepting a horizon.

## Confirmation of marginal-surface candidates

Revision 305ff3cc1dc0fc2d3a638c655a644a8e93946ace completed each of the six single runs to Mt=24 on its finest grid. The primary purpose of the next series is to distinguish numerically persistent trapping from a thin one-cell sign change, mass-constraint drift or a Gaussian-chart degeneration. The kink force now uses the volume fraction of the two subcell branches reconstructed in each radial cell. This removes the artificial locking of a displaced interface to mesh points, while retaining the original potential. We record the first and subsequent future marginal surfaces for another 0.4 proper-time units where the chart permits. The independently quadrature-integrated mass includes the momentum flux term; events now include that mass, the radius-derived mass function, the radial label and the bracket in time. Test the same isolated constituents, a separation grid and finer dx=0.01/0.005 for the earlier candidates. Q-hole mode signs, normalizations, central regularity, outer background and energy input are unchanged across comparisons. Both null signs, margin, conservation and convergence determine which observations can be attributed to the model. Results can include an unresolved window.
