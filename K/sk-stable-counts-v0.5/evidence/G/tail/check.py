from flint import arb, ctx

ctx.prec = 160
def upper(radius):
    a, b = arb("1.55"), arb(".506")
    def lower_tail(c):
        return ((arb(radius)-c)/arb(2).sqrt()).erfc()/2
    return 4*130*10**5*(arb("1.5")+(a*a+b*b)/2).exp()*(lower_tail(a)+lower_tail(b))

for radius in (18, 6):
    value = upper(radius)
    print(radius, value)
    assert (value < arb("1e-50")) if radius == 18 else (value > arb("1e-50"))
