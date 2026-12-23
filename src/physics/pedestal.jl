document[Symbol("Physics pedestal")] = Symbol[]

"""
    pedestal_search_tolerance

Tolerances of the one-dimensional (Brent, relative) and simplex (Nelder-Mead) searches used to blend core
and pedestal profiles. The defaults are the values these searches have always used; they can be tightened,
for example to compare derivatives of the result with finite differences.
"""
const pedestal_search_tolerance = (brent=Ref(1E-3), simplex=Ref(1E-6))

function diffnorm(A::AbstractVector{<:Real}, B::AbstractVector{<:Real})
    @assert length(A) == length(B)
    return @inbounds norm(A[k] - B[k] for k in eachindex(A))
end

"""
    blend_core_edge_Hmode(
        profile::AbstractVector{<:Real},
        rho::AbstractVector{<:Real},
        ped_height::Real,
        ped_width::Real,
        tr_bound0::Real,
        tr_bound1::Real;
        method::Symbol=:shift)

Blends the core profiles to the pedestal for H-mode profiles, making sure the Z's at tr_bound0 and tr_bound1 match the Z's from the original profile
"""
function blend_core_edge_Hmode(
    profile::AbstractVector{<:Real},
    rho::AbstractVector{<:Real},
    ped_height::Real,
    ped_width::Real,
    tr_bound0::Real,
    tr_bound1::Real;
    method::Symbol=:shift)

    function cost_find_EPED_exps(
        x::AbstractVector{<:Real},
        ped_height::Real,
        ped_width::Real,
        rho::AbstractVector{<:Real},
        profile::AbstractVector{<:Real},
        p_targets::AbstractVector{<:Real},
        z_targets::AbstractVector{<:Real},
        rho_targets::AbstractVector{<:Real})

        expin = abs(x[1])
        expout = abs(x[2])
        profile_ped = Hmode_profiles(profile[end], ped_height, length(rho), expin, expout, ped_width)
        z_ped = -calc_z(rho, profile_ped, :backward)
        z_ped_values = interp1d(rho, z_ped).(rho_targets)
        p_values = interp1d(rho, profile_ped).(rho_targets)

        # Z's can be matched both by varying the value as well as the gradients
        # Here we want to keep the values as fixed as possible, while varying the gradients
        return diffnorm(z_targets, z_ped_values) / sum(abs, z_targets) + diffnorm(p_targets, p_values) / sum(abs, p_targets)
    end

    @assert 0.0 < ped_height "invalid ped_height = $(ped_height)"
    @assert 0.0 < ped_width < 1.0 "invalid ped_width = ($ped_width)"
    @assert rho[end] == 1.0

    z_profile = -calc_z(rho, profile, :backward)
    rho_targets = StaticArrays.@SVector[tr_bound0, tr_bound1]
    z_targets = interp1d(rho, z_profile).(rho_targets)
    p_targets = interp1d(rho, profile).(rho_targets)

    # figure out expin and expout such that the Z's of Hmode_profiles match the z_targets from transport
    expin = 1.0
    expout = 1.0
    x_guess = StaticArrays.@MVector[expin, expout]
    D = promote_type(eltype(profile), typeof(ped_height), typeof(ped_width))
    if D <: ForwardDiff.Dual
        # search on value parts, then derivatives of the exponents from the implicit function theorem
        cost = x -> cost_find_EPED_exps(x, ped_height, ped_width, rho, profile, p_targets, z_targets, rho_targets)
        res = Optim.optimize(x -> force_float64(cost(x)), x_guess, Optim.NelderMead(), Optim.Options(; g_tol=pedestal_search_tolerance.simplex[]))
        xstar = Float64[res.minimizer[1], res.minimizer[2]]
        if IMPLICIT_DERIVATIVES[]
            # The derivative depends on which kind of minimum this is (see `_implicit_EPED_exps`), and that can
            # only be told apart at a tightly converged minimum: the search is continued to a tight tolerance for
            # the derivative, while the values remain those of the search at its usual tolerance.
            polished = Optim.optimize(x -> force_float64(cost(x)), copy(xstar), Optim.NelderMead(), Optim.Options(; g_tol=1E-14, iterations=5000))
            exps_polished = _implicit_EPED_exps(cost, Float64[polished.minimizer[1], polished.minimizer[2]], D, ped_height, ped_width, rho, profile, p_targets, z_targets, rho_targets)
            exps = [xstar[j] + _derivative_part(exps_polished[j]) * (sign(xstar[j]) == sign(ForwardDiff.value(exps_polished[j])) ? 1 : -1) for j in 1:2]
        else
            exps = D.(xstar)
        end
        expin = abs(exps[1])
        expout = abs(exps[2])
    else
        res = Optim.optimize(
            x -> cost_find_EPED_exps(x, ped_height, ped_width, rho, profile, p_targets, z_targets, rho_targets),
            x_guess,
            Optim.NelderMead(),
            Optim.Options(; g_tol=pedestal_search_tolerance.simplex[])
        )
        expin = abs(res.minimizer[1])
        expout = abs(res.minimizer[2])
    end

    return blend_core_edge_EPED(profile, rho, ped_height, ped_width, tr_bound0, tr_bound1, expin, expout; method)
end

# Derivatives of the exponents found by the search in `blend_core_edge_Hmode`.
#
# The cost is the sum of two norms (mismatch of the inverse scale lengths and of the values at the two
# blending radii) over two unknowns that enter through their absolute value. Its minimum is of one of
# three kinds, and the condition that defines the exponents, hence their derivative, differs:
#   - one of the two mismatches vanishes exactly: the cost has a kink there and the exponents are the
#     solution of that mismatch being zero;
#   - an exponent sits at zero, the kink of the absolute value: it stays there;
#   - otherwise the cost is smooth at the minimum and its gradient vanishes.
# An exponent sits at the kink when setting it to zero does not raise the cost (beyond the convergence of the
# search). Being small is not enough: a small exponent can also sit at a smooth minimum close to zero, where
# it moves with the inputs.
function _implicit_EPED_exps(cost, xstar::Vector{Float64}, ::Type{D}, ped_height, ped_width, rho, profile, p_targets, z_targets, rho_targets) where {D<:ForwardDiff.Dual}
    function mismatches(x)
        profile_ped = Hmode_profiles(profile[end], ped_height, length(rho), abs(x[1]), abs(x[2]), ped_width)
        z_ped = -calc_z(rho, profile_ped, :backward)
        mismatch_z = collect(z_targets .- interp1d(rho, z_ped).(rho_targets)) ./ sum(abs, z_targets)
        mismatch_p = collect(p_targets .- interp1d(rho, profile_ped).(rho_targets)) ./ sum(abs, p_targets)
        return mismatch_z, mismatch_p
    end

    small_exponent = 1E-2 # only exponents up to this size are tested for sitting at zero
    kink_rtol = 1E-6 # largest rise of the cost, relative to the cost, when an exponent at zero is set to zero
    cost_star = force_float64(cost(xstar))
    function at_kink(j)
        abs(xstar[j]) <= small_exponent || return false
        x_zero = copy(xstar)
        x_zero[j] = 0.0
        return force_float64(cost(x_zero)) - cost_star <= kink_rtol * abs(cost_star)
    end
    free = [j for j in eachindex(xstar) if !at_kink(j)]
    dx = zeros(length(xstar), _npartials(D))
    if !isempty(free) && IMPLICIT_DERIVATIVES[]
        embed(xf) = [j in free ? xf[findfirst(==(j), free)] : oftype(xf[1], xstar[j]) for j in eachindex(xstar)]
        x0 = D.(xstar[free])
        r_z, r_p = mismatches(embed(x0))
        tol = 1E-6
        if norm(ForwardDiff.value.(r_z)) < tol || norm(ForwardDiff.value.(r_p)) < tol
            pick = norm(ForwardDiff.value.(r_z)) < tol ? 1 : 2
            r = xf -> mismatches(embed(xf))[pick]
            J = ForwardDiff.value.(ForwardDiff.jacobian(r, x0))
            dx[free, :] .= -(LinearAlgebra.pinv(J; rtol=1E-10) * _partials_matrix(pick == 1 ? r_z : r_p))
        else
            c = xf -> cost(embed(xf))
            gθ = _partials_matrix(ForwardDiff.gradient(c, x0))
            H = ForwardDiff.value.(ForwardDiff.hessian(c, x0))
            dx[free, :] .= -(LinearAlgebra.pinv((H .+ H') ./ 2; rtol=1E-10) * gθ)
        end
    end
    return _with_partials(D, xstar, dx)
end

@compat public blend_core_edge_Hmode
push!(document[Symbol("Physics pedestal")], :blend_core_edge_Hmode)

"""
    blend_core_edge_EPED(
        profile::AbstractVector{<:Real},
        rho::AbstractVector{<:Real},
        ped_height::Real,
        ped_width::Real,
        nml_bound::Real,
        ped_bound::Real;
        expin::Real,
        expout::Real;
        method::Symbol=:shift)

Blends the core and pedestal for given profile to match ped_height, ped_width using nml_bound and ped_bound as blending boundaries

The separatrix value `profile[end]` is preserved
"""
function blend_core_edge_EPED(
    profile::AbstractVector{<:Real},
    rho::AbstractVector{<:Real},
    ped_height::Real,
    ped_width::Real,
    nml_bound::Real,
    ped_bound::Real,
    expin::Real,
    expout::Real;
    method::Symbol=:shift
)
    # H-mode profile used for pedestal
    # NOTE: Note that we do not provide a core value as this causes the pedestal solution to depend on the core solution
    #       which breaks finding self-consistent core-pedestal solution through an optimizer
    profile_ped = _ped_height_at_09_fixed_edge(rho, Hmode_profiles(profile[end], ped_height, length(rho), expin, expout, ped_width), ped_height)
    return blend_core_edge(profile, profile_ped, rho, nml_bound, ped_bound; method)
end

@compat public blend_core_edge_EPED
push!(document[Symbol("Physics pedestal")], :blend_core_edge_EPED)

"""
    blend_core_edge(
        profile::AbstractVector{<:Real},
        profile_ped::AbstractVector{<:Real},
        rho::AbstractVector{<:Real},
        nml_bound::Real,
        ped_bound::Real;
        method::Symbol=:shift)

Blends core and edge profiles via inverse-scale-lengths method using `nml_bound` and `ped_bound` as blending boundaries

Different methods for connecting core region are:

  - z: inverse scale length
  - shift: add/subract constant to core region
  - scale: multiply/divide by a constant the core region
"""
function blend_core_edge(
    profile::AbstractVector{<:Real},
    profile_ped::AbstractVector{<:Real},
    rho::AbstractVector{<:Real},
    nml_bound::Real,
    ped_bound::Real;
    method::Symbol=:shift
)
    @assert rho[end] == 1.0
    @assert nml_bound <= ped_bound "Unable to blend the core-pedestal because the nml_bound $nml_bound > ped_bound top $ped_bound"
    @assert length(profile) == length(profile_ped) == length(rho)
    iped = argmin_abs(rho, ped_bound)
    inml = argmin_abs(rho, nml_bound)

    z_profile = -calc_z(rho, profile, :backward)
    z_nml = z_profile[inml]

    # linear z between nml and pedestal
    if nml_bound < ped_bound
        z_profile_ped = -calc_z(rho, profile_ped, :backward)
        z_ped = z_profile_ped[iped]
        z_profile[inml:iped] = (z_nml - z_ped) ./ (rho[inml] - rho[iped]) .* (rho[inml:iped] .- rho[inml]) .+ z_nml
    end

    # integrate from pedestal inward
    profile_new = deepcopy(profile_ped)
    profile_new[inml:iped] .= integ_z(rho[inml:iped], z_profile[inml:iped], profile_ped[iped])

    # different blending strategies for the core
    @assert method in (:shift, :scale, :z)
    if method == :shift
        profile_new[inml:iped] .= integ_z(rho[inml:iped], z_profile[inml:iped], profile_ped[iped])
        profile_new[1:inml-1] = profile[1:inml-1] .- profile[inml] .+ profile_new[inml]
    elseif method == :scale
        profile_new[inml:iped] .= integ_z(rho[inml:iped], z_profile[inml:iped], profile_ped[iped])
        profile_new[1:inml-1] .= profile[1:inml-1] ./ profile[inml] .* profile_new[inml]
    elseif method == :z
        profile_new[1:iped] .= integ_z(rho[1:iped], z_profile[1:iped], profile_ped[iped])
    end

    return profile_new
end

"""
    blend_core_edge_Lmode(
        profile::AbstractVector{<:Real},
        rho::AbstractVector{<:Real},
        ped_height::Real,
        ped_width::Real,
        tr_bound0::Real,
        tr_bound1::Real)

Blends the core profiles to the pedestal for L-mode profiles, making sure the Z's at tr_bound1 matches the Z's from the original profile

NOTE: ped_width, tr_bound0, tr_bound1 are not utilized
"""
function blend_core_edge_Lmode(
    profile::AbstractVector{<:Real},
    rho::AbstractVector{<:Real},
    ped_height::Real,
    ped_width::Real,
    tr_bound0::Real,
    tr_bound1::Real
)
    @assert rho[end] == 1.0
    return blend_core_edge_Lmode(profile, rho, ped_height, tr_bound1)
end

function blend_core_edge_Lmode(
    profile::AbstractVector{<:Real},
    rho::AbstractVector{<:Real},
    value::Real,
    rho_bound::Real
)
    @assert rho[end] == 1.0

    res = Optim.optimize(α -> force_float64(cost_WPED_α!(rho, profile, α, value, rho_bound)), -500, 500, Optim.Brent(); rel_tol=pedestal_search_tolerance.brent[])
    D = promote_type(eltype(profile), typeof(value))
    if D <: ForwardDiff.Dual
        # derivative of the exponent from the implicit function theorem on the signed mismatch
        profile0 = copy(profile)
        G = u -> (profile .= profile0; [residual_WPED_α!(rho, profile, u[1], value, rho_bound)])
        α = implicit_solution(G, Float64[res.minimizer], D; atol=1E-2)[1]
        profile .= profile0
        cost_WPED_α!(rho, profile, α, value, rho_bound)
    else
        cost_WPED_α!(rho, profile, res.minimizer, value, rho_bound)
    end

    return profile
end

@compat public blend_core_edge_Lmode
push!(document[Symbol("Physics pedestal")], :blend_core_edge_Lmode)

function cost_WPED_α!(rho::AbstractVector{<:Real}, profile::AbstractVector{<:Real}, α::Real, value_ped::Real, rho_ped::Real)
    @assert rho[end] == 1.0

    rho_ped_idx = argmin_abs(rho, rho_ped)

    profile_ped = exponential_profile(rho, rho_ped, value_ped, profile[end], α)
    z_profile_ped = calc_z(rho, profile_ped, :backward)

    profile .+= (-profile[rho_ped_idx] + value_ped)
    z_profile = calc_z(rho, profile, :backward)

    profile[rho_ped_idx+1:end] .= interp1d(rho, profile_ped).(rho[rho_ped_idx+1:end])

    cost = abs.((z_profile[rho_ped_idx] - z_profile_ped[rho_ped_idx]) / z_profile[rho_ped_idx])
    return cost
end

"""
    residual_WPED_α!(rho, profile, α, value_ped, rho_ped)

Same update of `profile` as `cost_WPED_α!`, returning the signed relative mismatch of the inverse scale
lengths at the pedestal boundary (`cost_WPED_α!` is its absolute value)
"""
function residual_WPED_α!(rho::AbstractVector{<:Real}, profile::AbstractVector{<:Real}, α::Real, value_ped::Real, rho_ped::Real)
    @assert rho[end] == 1.0
    rho_ped_idx = argmin_abs(rho, rho_ped)
    profile_ped = exponential_profile(rho, rho_ped, value_ped, profile[end], α)
    z_profile_ped = calc_z(rho, profile_ped, :backward)
    profile .+= (-profile[rho_ped_idx] + value_ped)
    z_profile = calc_z(rho, profile, :backward)
    profile[rho_ped_idx+1:end] .= interp1d(rho, profile_ped).(rho[rho_ped_idx+1:end])
    return (z_profile[rho_ped_idx] - z_profile_ped[rho_ped_idx]) / z_profile[rho_ped_idx]
end

"""
    pedestal_finder(profile::Vector{T}, psi_norm::Vector{T}; do_plot::Bool=false) where {T<:Real}

Finds the pedetal height and width using the EPED1 definition.

NOTE: The width is limited to be between 0.01 and 0.1.
If the width is at the 0.1 boundary it is likely an indication that the profile is not a typical H-mode profile.
The height is the value of the profile evaluated at (1.0 - width)
"""
function pedestal_finder(profile::Vector{T}, psi_norm::Vector{T}; do_plot::Bool=false, guess=nothing) where {T<:Real}
    @assert psi_norm[end] == 1.0

    psi_norm0 = range(T(0.0), T(1.0), length(profile))
    profile0 = interp1d(psi_norm, profile).(psi_norm0)

    mask = psi_norm0

    function cost_function(params::Vector{T}) where {T<:Real}
        width0 = mirror_bound(params[1], 0.01, 0.1)
        height0 = interp1d(psi_norm0, profile0)(1.0 - width0)
        core0 = abs(params[2])
        expin0 = abs(params[3]) + 1.0
        expout0 = abs(params[4]) + 1.0
        offset0 = mirror_bound(params[5], 0.0, width0 * 0.4)

        profile_fit0 = Hmode_profiles(profile0[end], height0, core0, length(profile0), expin0, expout0, width0 - offset0; offset=offset0)

        return norm(mask .* (profile_fit0 .- profile0))
    end

    if guess !== nothing
        width = guess.width
        height = interp1d(psi_norm0, profile0)(1.0 - width)
        core = profile[1]
        expin = guess.expin
        expout = guess.expout
        offset = guess.offset
    else
        width = (1.0 - psi_norm0[argmax(psi_norm0 .* abs.(gradient(psi_norm0, profile0)))]) * 2.0
        height = interp1d(psi_norm0, profile0)(1.0 - width)
        core = profile[1]
        expin = 1.0
        expout = 1.0
        offset = 0.0
    end

    res = Optim.optimize(params -> cost_function(params), [width, core, expin - 1.0, expout - 1.0, offset], Optim.NelderMead())

    width = mirror_bound(res.minimizer[1], 0.01, 0.1)
    height = interp1d(psi_norm0, profile0)(1.0 - width)
    core = abs(res.minimizer[2])
    expin = 1.0 + abs(res.minimizer[3])
    expout = 1.0 + abs(res.minimizer[4])
    offset = mirror_bound(res.minimizer[1], 0.0, width * 0.4)

    if do_plot
        profile_fit = Hmode_profiles(profile[end], height, core, length(profile), expin, expout, width - offset; offset)
        p = plot(psi_norm0, profile0; label="profile", marker=:circle, markersize=1)
        plot!(p, psi_norm0, profile_fit; label="fit")
        hline!(p, [height]; ls=:dash, primary=false)
        vline!(p, [1.0 .- width]; ls=:dash, primary=false)
        scatter!(p, [1.0 - width], [height]; primary=false)
        display(p)
    end

    return (height=height, width=width, expin=expin, expout=expout, offset=offset, core=core, edge=profile[end])
end

@compat public pedestal_finder
push!(document[Symbol("Physics pedestal")], :pedestal_finder)

"""
    ped_height_at_09(rho::AbstractVector{T}, profile::AbstractVector{T}, height09::T) where {T<:Real}

Scale density profile so that value at rho=0.9 is height09
"""
function ped_height_at_09(rho::AbstractVector{T}, profile::AbstractVector{T}, ped_height::T) where {T<:Real}
    return profile / interp1d(rho, profile).(0.9) * ped_height
end

@compat public ped_height_at_09
push!(document[Symbol("Physics pedestal")], :ped_height_at_09)

# Scales the part of the profile above its edge value, so that the profile is `ped_height` at rho=0.9 while
# `profile[end]` does not change (`ped_height_at_09` scales the edge value too).
# Falls back to `ped_height_at_09` when no positive scaling does this (e.g. `ped_height` below the edge value).
function _ped_height_at_09_fixed_edge(rho::AbstractVector{<:Real}, profile::AbstractVector{<:Real}, ped_height::Real)
    edge = profile[end]
    scale = (ped_height - edge) / (interp1d(rho, profile).(0.9) - edge)
    if isfinite(scale) && scale > 0.0
        return edge .+ (profile .- edge) .* scale
    else
        return ped_height_at_09(rho, profile, ped_height)
    end
end

"""
    pedestal_tanh_width_half_maximum(rho::AbstractVector{T}, profile::AbstractVector{T}; rho_pedestal_full_height::Float64=0.9, tanh_width_to_09_factor::Float64=0.85)

Estimates the tanh-width at half-maximum of a pedestal profile, based on a hyperbolic tangent fit

  - `rho_pedestal_full_height`: The normalized flux coordinate at which the pedestal is considered to reach full height.
  - `tanh_width_to_09_factor`: Factor to convert the pedestal width at full height (ρ = 0.9) to a hyperbolic tangent profile width.
"""
function pedestal_tanh_width_half_maximum(
    rho::AbstractVector{T},
    profile::AbstractVector{T};
    rho_pedestal_full_height::Float64=0.9,
    tanh_width_to_09_factor::Float64=0.85
) where {T<:Real}
    index = rho .>= rho_pedestal_full_height
    profile09 = (IMAS.interp1d(rho, profile)(rho_pedestal_full_height) - profile[end]) * tanh_width_to_09_factor + profile[end]
    profile10 = profile[end]
    profilex = (profile10 + profile09) / 2
    tanh_width = (1.0 - IMAS.intersection(rho[index], profile[index], [T(0.0), T(1.0)], [profilex, profilex]).crossings[end][1]) * 2
    return tanh_width
end

@compat public pedestal_tanh_width_half_maximum
push!(document[Symbol("Physics pedestal")], :pedestal_tanh_width_half_maximum)

"""
    h_mode_detector(rho::AbstractVector{T}, electrons_pressure::AbstractVector{T}; threshold::Float64=0.4, do_plot::Bool=false) where {T<:Real}

Given a profile (works well with electron pressure) it identifies the presence of a pedestal.

This function works by comparing the average inverse scalelength in the core region (rho < 0.7)
against the maximum inverse scalelength (typically at the pedestal). If the ratio is below
the threshold, it indicates a steep pedestal with a flat core, characteristic of H-mode.
"""
function h_mode_detector(rho::AbstractVector{T}, electrons_pressure::AbstractVector{T}; threshold::Float64=0.4, do_plot::Bool=false) where {T<:Real}
    # Step 1: Profile preprocessing to avoid division by zero in gradient calculations
    # Add small offset (mean value) to prevent numerical issues when profile has very small values
    # This ensures robust inverse scale length computation without affecting gradient structure
    p = electrons_pressure
    n = length(p)
    v = p .+ sum(p) / n

    # Step 2: Calculate inverse scale length z = -1/L = -(1/p)(dp/drho)
    z = -IMAS.calc_z(rho, v, :backward)

    # Step 3: Find location of maximum gradient (steepest part of pedestal)
    # This typically corresponds to the pedestal foot where transport barriers form
    imaxZ = argmax(z)
    maxz = z[imaxZ]          # Maximum inverse scale length value
    rho0 = rho[imaxZ]        # Radial location of maximum gradient
    # Step 4: Calculate average inverse scale length in the core region
    # Use a fixed core region (rho < 0.7) which is well inside any pedestal
    # This is more robust than using an arbitrary reference point based on pedestal width
    core_mask = rho .< 0.7
    z_core_avg = sum(z[core_mask]) / sum(core_mask)

    # Step 5: Apply H-mode classification criteria
    # Both conditions must be satisfied for H-mode detection:
    if rho0 > 0.8 && rho0 < 1.0 &&     # Maximum gradient must be in pedestal region (not core or edge)
       (z_core_avg / maxz) < threshold  # Gradient ratio test: core gradients much smaller than pedestal gradients
        hmode = true
    else
        hmode = false
    end
    # Optional diagnostic plotting
    if do_plot
        # Plot normalized profile (red for H-mode, blue for L-mode)
        plot(rho, p / maximum(p); label=hmode ? "H-mode" : "L-mode", xlim=(0, 1), ylim=(0, 1), color=hmode ? :red : :blue)
        # Plot normalized inverse scale length profile
        plot!(rho, z / maxz; label="z/maxz", xlim=(0, 1), ylim=(0, 1), color=:black)
        # Mark core region boundary
        vline!([0.7]; label="Core boundary (ρ=0.7)")
        # Mark threshold line and core average
        hline!([threshold]; label="Threshold", color=:red, ls=:dash)
        display(hline!([z_core_avg / maxz]; label="Core avg z/maxz", color=:green, ls=:dash))
    end

    return hmode
end

"""
    pedestal_poloidal_beta(eqt::IMAS.equilibrium__time_slice, pped::Real)

Poloidal beta of the pedestal pressure `pped` [Pa]:

    βₚ,ped = pped / (Bp² / 2μ₀)

with `Bp` the average poloidal magnetic field of the equilibrium (`b_field_poloidal_average`), the
same convention that the global `eqt.global_quantities.beta_pol` uses for the volume averaged
pressure. This is the beta that sets the analytic EPED pedestal width `w_ped = 0.076·√βₚ,ped`
"""
function pedestal_poloidal_beta(eqt::IMAS.equilibrium__time_slice, pped::Real)
    Bp = b_field_poloidal_average(eqt)
    return abs(pped / (Bp^2 / 2.0 / mks.μ_0))
end

@compat public pedestal_poloidal_beta
push!(document[Symbol("Physics pedestal")], :pedestal_poloidal_beta)
