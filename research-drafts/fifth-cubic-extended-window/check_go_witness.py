"""Exact verification of the point in Eugene Go's MathOverflow answer 519865 (2026-12-20)."""
x,y,z = 78417737604346066,19775147899571350,70541988543237903
value = 482217453752926104555491218839466390950117361815494
assert (3*x-1)*y*y + x*z*z == x**3-2 == value
assert x > 10**11
print(value)
