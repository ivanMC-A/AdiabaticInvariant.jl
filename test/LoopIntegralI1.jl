using AdiabaticInvariant

# Defining magnetic information
function mInfo(r;potential = true)
    if potential
        return [0,r[1] + 0.01*sin(3*r[1] + 1*r[2]) + 0.03*sin(1*r[1] + 3*r[2]),0]
    else
        return [0,0,1 + 0.03*cos(3*r[1] + 1*r[2]) + 0.03*cos(1*r[1] + 3*r[2])]
    end
end

A = x -> mInfo(x)
B = x -> mInfo(x, potential = false)

u0 = [2.5,3,0,√2,0,0,0]
ϵ = 0.01

FFO = get_FFO(ϵ, B, A)

x, pspt, pst = FFO(u0)