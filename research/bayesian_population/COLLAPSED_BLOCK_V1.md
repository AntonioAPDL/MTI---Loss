# One bounded Gaussian location-block alternative

Prospective amendment, computational validation v1. The original conditional
sampler is correct and remains the default. Eight independent K20/K40 repeats
failed the augmented diagnostic gate; global-location/empty-component auxiliary
coupling is a plausible computational mechanism, not a scientific-performance
result. This amendment permits ONE exact alternative block, without changing
priors, likelihoods, truncation or any acceptance threshold. No repeated tuning.
The earlier conservative engineering selection is expanded only by this block.

Conditional on allocations z and component variances v, integrate all component
locations m. Let n_j and xbar_j denote counts and means, k_j=k0+n_j, and
A_j=k0*n_j/k_j (zero for an empty component). The normal prior g~N(g0,s0^2)
and integrated Gaussian likelihood give

    precision(g | v,z,y) = s0^-2 + sum_j A_j/v_j
    canonical mean = g0/s0^2 + sum_j A_j*xbar_j/v_j.

This follows directly by completing the square in
exp[-(g-g0)^2/(2s0^2)-sum_j A_j*(xbar_j-g)^2/(2v_j)].
Empty component locations contribute no data information about g. Integrating
their conditional normal densities gives one; variance-prior truncation
normalizers do not depend on g. For s0=0, keep g fixed.

A valid sweep is: sample allocations under current m,v,weights; update v from
the existing m-integrated conditional given g,z; sample g from the above
m-integrated conditional given new v,z; sample ALL m from their existing normal
conditional given new g,v,z; update weights given z. The first two continuous
updates are Gibbs on the marginal (v,g) conditional on z; restoring m afterward
recovers the joint target. Weights given z are independent of those continuous
parameters. This composition preserves the SAME finite posterior. Updating g
marginally and then retaining old m would be invalid; the code must redraw m.
This is a conjugate blocked computation, not a new population model.

Independent checks before diagnostic fits: exact global conditional algebra,
K1 numerical integration of the marginal variance posterior and conditional
location moments with a random global prior, plus the existing fixed-global K1
checks. Existing conditional-mode seed arrays must remain identical. A failed
check stops this alternative; it cannot be promoted on speed or favorable fit.

Prespecified evaluation: the same four archived normal/heavy n100/500 samples,
K20 and K40, four independent chains, 1000 warmup+1000 retained, new engineering
coordinate 74 plus law/n/K/chain. At most eight alternative fits, without
extension/tuning. Compare state/global/occupancy/tail diagnostics and ESS/CPU
to the preserved original repeats. Qualified state/terminal banks may receive
bounded target diagnostics; otherwise use only 64 chain-stratified numerical
path draws and fixed-action q diagnostics with explicit failed qualification.
All existing Rhat<=1.01, bulk/tail ESS>=400, terminal<=.001 and q-MCSE criteria
remain. No empirical constant indicator is automatically certified.

Forecast: roughly 200--400 CPU seconds for the eight fits, plus numerical
target subsets, well inside the remaining engineering cap. Stop at the same
1800s invocation limit and 16 aggregate CPU-hour ceiling. No default adoption,
no scientific pilot, no new study stream and no confirmation lock are implied.
