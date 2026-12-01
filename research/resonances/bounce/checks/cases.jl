# Benchmark potentials shared by the check scripts. V(q) is the polynomial
# given to `Potential`; the Hamiltonian is H = -½∂ₓ² + V(gx)/g², ħ = g².
#
# θL, θR are rays inside the Stokes sectors that define the Gamow–Siegert state:
# on a side where V → -∞ (escape) the sector next to the real axis is centred
# at π/(d+2); on a side where V → +∞ beyond a deeper well (false vacuum) the
# real axis is itself a sector centre and the next one is centred at 2π/(d+2).
# The right ray is rotated counterclockwise, the left one is its image under
# x → -x, so that Im E < 0.
using BenderWu

const CASES = [
    (name="cubic", formula="q²/2 - q³",
     pot=Potential([1//2, -1//1]), θL=big(π), θR=big(π) / 5, exits=1, rational=true),
    (name="inverted quartic", formula="q²/2 - q⁴",
     pot=Potential([1//2, 0//1, -1//1]), θL=7big(π) / 6, θR=big(π) / 6, exits=2, rational=true),
    (name="asymmetric quartic", formula="½q²(1-q)(1+2q)",
     pot=Potential([1//2, 1//2, -1//1]), θL=7big(π) / 6, θR=big(π) / 6, exits=2, rational=true),
    (name="tilted double well (false vacuum)", formula="½q²(1-q)(1-q/3)",
     pot=Potential([1//2, -2//3, 1//6]), θL=big(π), θR=big(π) / 3, exits=1, rational=true),
    (name="inverted sextic", formula="q²/2 - q⁶",
     pot=Potential([2 => 1//2, 6 => -1//1]), θL=9big(π) / 8, θR=big(π) / 8, exits=2, rational=true),
    (name="triple well (false vacuum, two exits)", formula="½q²(1-q²)(1-q²/4)",
     pot=Potential([2 => 1//2, 4 => -5//8, 6 => 1//8]), θL=5big(π) / 4, θR=big(π) / 4, exits=2, rational=true),
    (name="quintic (false vacuum right, escape left)", formula="q²/2 - 5q³/12 - q⁴/12 + q⁵/12",
     pot=Potential([1//2, -5//12, -1//12, 1//12]), θL=8big(π) / 7, θR=2big(π) / 7, exits=2, rational=false),
]
