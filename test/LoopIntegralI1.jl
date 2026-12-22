## 1. Dependencies

using CairoMakie
using AdiabaticInvariant

## 2. Magnetic field configurations
function prlB(r;potential = true)
    if potential
        return [0,r[1] + 0.01*sin(3*r[1] + 1*r[2]) + 0.03*sin(1*r[1] + 3*r[2]),0]
    else
        return [0,0,1 + 0.03*cos(3*r[1] + 1*r[2]) + 0.03*cos(1*r[1] + 3*r[2])]
    end
end

function constB(r)
    B0 = 3
    B = [0,0,B0]
    A = [0,B0*r[1],0]
    return B,A
end

## 3. Analytical calculations

function analytic_I1(ϵ,r0,B)
    v_perp2 =r0[4]^2 + r0[5]^2      
    return ϵ^2*π*v_perp2/B(r0)[3]
end

function cont_analytic_I1(t, ϵ, u0, B)
    r2 = u0[4]^2 + u0[5]^2
    B0 = B(u0)[3]
    return ϵ^2 * r2*(t/2 + sin(2*B0 * t)/(4*B0)) + ϵ*(√r2) * u0[1] * (cos(B0*t)-1)  
end

function numerical_I1(FFO,u0)
    x, _, _ = FFO(u0)
    I1 = x[7,end]
    return I1, x
end

## 4. Numerical calculations

function error_I1(ϵ,r0,B,A)
    FFO = get_FFO(ϵ,B,A)
    I1_exact = analytic_I1(ϵ,r0,B)
    I1_num, _ = numerical_I1(FFO,r0)
    rel_err = abs(I1_num - I1_exact)/abs(I1_exact)
    abs_err = abs(I1_num - I1_exact)
    return rel_err, abs_err
end



## 5. Visualization tool

function plot_I1(sol)
    I1 = sol[7,:]
    fig = Figure()
    ax = Axis(fig[1,1],
        xlabel = L"t",
        ylabel = L"I_1",
        title = "Accumulated Loop Integral",
        aspect = DataAspect()
    )
    lines!(ax,sol.t,I1)
    return fig
end

function plot_errors(ϵs, rel_errors, abs_errors;
    color = :royalblue,
    label = "Standard gauge",
    markersize = 10,
    linewidth = 2,
    figsize = (1200, 500),
    xreversed = true
)
    fig = Figure(size=figsize)

    # Common axis settings
    axis_kwargs = (
        xlabel = L"\varepsilon",
        xscale = log10,
        yscale = log10,
        xreversed = xreversed,
        xlabelsize = 22,
        ylabelsize = 22
    )

    # Relative error
    ax_rel = Axis(fig[1, 1];
        title = "Relative error",
        ylabel = L"\frac{|I_1^{\mathrm{num}}-I_1^{\mathrm{anal}}|}{|I_1^{\mathrm{anal}}|}",
        axis_kwargs...
    )

    # Absolute error
    ax_abs = Axis(fig[1, 2];
        title = "Absolute error",
        ylabel = L"|I_1^{\mathrm{num}}-I_1^{\mathrm{anal}}|",
        axis_kwargs...
    )

    # Plot errors
    scatterlines!(ax_rel, ϵs, rel_errors;
        color, label, markersize, linewidth
    )

    scatterlines!(ax_abs, ϵs, abs_errors;
        color, label, markersize, linewidth
    )

    linkxaxes!(ax_rel, ax_abs)

    return fig, ax_rel, ax_abs
end


## 6. Main execution

### Constants

ϵ = 0.1
u0 = [2,3,0,√2,0,0,0]

### Calculating I1 in time for constant magnetic field

A_linear = x -> constB(x)[2]
B_const = x -> constB(x)[1]

FFO_ConstB = get_FFO(ϵ, B_const, A_linear)

_, sol = numerical_I1(FFO_ConstB,u0)

fig = plot_I1(sol)

I1_exact = [cont_analytic_I1(t, ϵ, u0, B_const) for t in sol.t]

max_error = maximum(abs.(sol[7, :] .- I1_exact))

### Calculating I1 for different values of epsilon

ϵs = 10.0 .^ range(-1, -6, length=30)

errors = [error_I1(ϵ, u0, B_const, A_linear) for ϵ in ϵs]

rel_I1 = first.(errors)
abs_I1 = last.(errors)

fig1, _, _ = plot_errors(ϵs, rel_I1, abs_I1)
display(fig1)