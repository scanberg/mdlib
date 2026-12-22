#!/usr/bin/env python3
"""What NumPy makes of the expressions the VIAL tests evaluate: writes unittest/vial_values.inl for test_vial_values.c.

    python3 tools/vial_values.py

VIAL is a subset of Python and its arrays follow NumPy's, so the same text runs in both. Add a line to CASES, run this, and
the test checks the shape, the kind and every value. What VIAL does otherwise on purpose is under SHIMS, and is all that is.
"""
import pathlib
import numpy as np

# The names every case can use. Floats are written so that they are exact in 32 bits.
PRELUDE = """\
v = [3.0, -1.5, 2.25, 0.5, -4.0]
w = [1.0, 2.0, -0.5, 4.0, 0.25]
n = [7, -3, 2, 2, 9, -8]
b = [True, False, True, True, False]
M = [[1.5, -2.0, 0.25, 4.0], [3.0, 0.5, -1.25, 2.0], [-0.75, 6.0, 1.0, -3.5]]
A = [[4.0, 1.0, 0.5], [1.0, 3.0, -1.0], [0.5, -1.0, 2.0]]
B = [[0.0, 2.0, -1.0], [1.5, 0.5, 3.0], [-2.0, 1.0, 0.25]]
P = [[1.0, 0.0, 0.5], [0.25, -2.0, 1.0], [3.0, 1.0, -1.0], [-1.0, 0.5, 2.0]]
T = reshape([0.5, 1.5, -2.0, 3.0, 4.5, -1.0, 2.0, 2.5, -3.5, 0.25, 1.0, -0.5], (2, 3, 2))
"""

CASES = """\
# arithmetic, and how it broadcasts
v + w
v - 2.0 * w
v * w / 4.0
w ** 2
2.0 ** w
-v
n // 2
n % 3
7 // n
-7 // 2
-7 % 3
7.5 // 2.0
-7.5 % 2.0
v % 1.0
n / 4
M + v[:4]
M * M[:, 0][:, None]
P[:, None] - P[None, :3]
v[:, None] * w[None, :3]
v > w
n == 2
n != 2
b and (v > 0.0)
b or (v > 0.0)
not b
# indices and slices
v[1]
v[-2]
v[1:4]
v[::-1]
v[-2::-2]
v[::2]
M[1]
M[:, 2]
M[-1, 1:]
M[::2, ::-1]
M[..., 0]
T[1, :, 0]
T[..., -1]
T[:, 1]
v[[0, 3, 3, 1]]
M[[2, 0]]
M[:, [3, 0]]
v[b]
v[v > 0.0]
M[M[:, 0] > 0.0]
A.T
M.T
T.T
# elementwise
abs(v)
abs(n)
floor(v)
floor(-0.5)
ceil(v)
round([0.5, 1.5, 2.5, -0.5, -1.5, 2.4, 2.6])
clip(v, -1.0, 2.0)
clip(n, 0, 7)
sqrt(abs(v))
exp(v)
exp(0.0)
log(abs(v))
log10([1000.0, 0.01, 2.0])
sin([0.0, 30.0, 90.0, -45.0, 400.0])
cos([0.0, 60.0, 180.0, -45.0, 400.0])
tan([0.0, 45.0, -60.0, 200.0])
asin([0.0, 0.5, -1.0])
acos([0.0, 0.5, -1.0])
atan([0.0, 1.0, -20.0])
atan2([1.0, 1.0, -1.0, -1.0, 0.0], [1.0, -1.0, -1.0, 1.0, -2.0])
atan2(v, 2.0)
where(v > 0.0, v, w)
where(b, 1.0, v)
where(M > 1.0, M, 0.0)
min(v, w)
max(v, w)
min(v, 1.0)
max(n, 2)
float(n)
int([2.75, -2.75, 0.5, -0.5])
unitless(v)
pi
# reductions
sum(v)
sum(n)
sum(b)
sum(M)
sum(M, axis=0)
sum(M, axis=1)
sum(M, axis=-1)
sum(T, axis=(0, 2))
sum(T, axis=1)
mean(v)
mean(n)
mean(M, axis=0)
mean(T, axis=(0, 1))
min(v)
min(M, axis=1)
max(n)
max(M, axis=0)
std(v)
std(n)
std(M, axis=0)
std(M, axis=1)
std(T, axis=(1, 2))
var(v)
var(M)
var(M, axis=0)
var(T, axis=0)
prod(w)
prod(n)
prod(M, axis=0)
median(v)
median(w[:4])
median(M, axis=1)
percentile(v, 25)
percentile(v, 90)
percentile(M, 40, axis=0)
any(v > 3.0)
any(M > 2.0, axis=0)
all(v > -5.0)
all(M > -2.5, axis=1)
argmin(v)
argmax(v)
argmin(n)
argmax([2, 9, 9, 1])
argmax(M, axis=0)
argmax(M, axis=1)
argmin(M, axis=0)
argmin(T, axis=1)
len(M)
# arrays
diff(v)
diff(M)
diff(M, axis=0)
diff(M, axis=1)
diff(T, axis=1)
diff(n)
cumsum(v)
cumsum(n)
cumsum(M, axis=0)
cumsum(M, axis=1)
sort(v)
sort(n)
sort(M, axis=0)
sort(M)
argsort(v)
argsort(n)
argsort(M, axis=0)
zeros(3)
zeros((2, 3))
ones(4)
ones((2, 2))
full(3, 2.5)
full((2, 2), -1.0)
zeros_like(v)
zeros_like(n)
ones_like(M)
ones_like(n)
shape(M)[1]
shape(T)[0]
linspace(0.0, 1.0, 5)
linspace(3.0, -1.0, 4)
linspace(2.0, 2.0, 1)
arange(0, 10, 3)
arange(1.0, 2.0, 0.25)
arange(5, 0, -2)
arange(0, 4)
eye(3)
reshape(M, (2, 6))
reshape(M, (4, -1))
reshape(v[:4], (2, 2))
flatten(M)
flatten(T)
concatenate((v, w))
concatenate([n, [1, 2]])
concatenate((M, P[:3]), axis=1)
concatenate((A, B))
[v, w]
[sum(v), 2.0, min(w)]
[x * x for x in v]
[x + y for x, y in zip(v, w)]
[i * 2 for i in range(4)]
[sum(r) for r in M]
[x for x in v if x > 0.0]
# linear algebra
dot(v, w)
dot(P, P[::-1])
dot(P, [1.0, -2.0, 0.5])
cross([1.0, 0.0, 0.0], [0.0, 1.0, 0.0])
cross(P, P[::-1])
cross(P, [1.0, -2.0, 0.5])
dot(n, n)
cross([1, 2, 3], [3, 4, 5])
norm(v)
norm(P)
norm(P, axis=0)
norm(P, axis=1)
norm(T, axis=0)
norm(T, axis=1)
norm(T, axis=-2)
normalize(v)
normalize(P)
A @ B
P @ A
A @ [1.0, 2.0, -1.0]
[1.0, 2.0, -1.0] @ B
v @ w
n @ n
[[1, 2], [3, 4]] @ [1, 1]
trace(A)
trace(B)
det(A)
det(B)
det([[0.0, 1.0], [1.0, 0.0]])
det(eye(4))
inv(A)
inv(B)
solve(A, [1.0, 2.0, -1.0])
solve(B, [1.0, 2.0, -1.0])
solve(A, B)
B @ inv(B)
eigh(A)[0]
e, u = eigh(A); x = u @ (e[:, None] * u.T)
e, u = eigh(A); x = u.T @ u
e, u = eigh(A); x = A @ u - u * e
"""


# ### SHIMS: where VIAL is not NumPy ###

def trig(f):    return lambda x: f(np.radians(x))           # angles are degrees
def arc(f):     return lambda *x: np.degrees(f(*x))
def two(f, g):  return lambda a, b=None, axis=None: f(a, axis=axis) if b is None else g(a, b)    # Python's min(a, b) too

def truth(op):                                              # and, or and not work on arrays, elementwise
    return lambda a, b: op(np.asarray(a, bool), np.asarray(b, bool))

SHIMS = dict(
    sin=trig(np.sin), cos=trig(np.cos), tan=trig(np.tan),
    asin=arc(np.arcsin), acos=arc(np.arccos), atan=arc(np.arctan), atan2=arc(np.arctan2),
    min=two(np.min, np.minimum), max=two(np.max, np.maximum),
    float=lambda x: np.asarray(x, np.float64), int=lambda x: np.trunc(x).astype(np.int32), unitless=lambda x: x,
    diff=lambda a, axis=0: np.diff(a, axis=axis),           # over the first dimension, not the last
    cumsum=lambda a, axis=0: np.cumsum(a, axis=axis),
    dot=lambda u, v: np.sum(np.multiply(u, v), axis=-1, dtype=float),   # NumPy's vecdot, and a float of ints as `@` is
    cross=lambda u, v: np.cross(u, v).astype(float), __matmul=lambda a, b: np.matmul(a, b).astype(float),
    norm=lambda v, axis=-1: np.linalg.norm(v, axis=axis),
    normalize=lambda v: v / np.linalg.norm(v, axis=-1, keepdims=True),
    argsort=lambda a, axis=-1: np.argsort(a, axis=axis, kind="stable"),
    arange=lambda lo, hi, step=1: np.arange(lo, hi, step, dtype=np.float64),    # a float array always
    flatten=np.ravel, shape=lambda a: np.array(np.shape(a)), concatenate=np.concatenate,
    trace=np.trace, det=np.linalg.det, inv=np.linalg.inv, solve=np.linalg.solve, eigh=np.linalg.eigh, pi=np.pi,
)
SAME = "abs floor ceil round clip sqrt exp log log10 where sum mean std var prod median percentile any all argmin argmax " \
       "sort zeros ones full zeros_like ones_like linspace eye reshape".split()


def array(x):
    try: return np.array(x)
    except ValueError: return x                             # what concatenate takes, of unlike lengths


def literal(node):
    """List literals are arrays, and and, or and not are elementwise: rewritten in the tree, the text being VIAL's."""
    import ast
    class Rewrite(ast.NodeTransformer):
        def visit_List(self, n):
            self.generic_visit(n)
            return ast.Call(ast.Name("__array", ast.Load()), [n], [])
        def visit_ListComp(self, n):
            self.generic_visit(n)
            return ast.Call(ast.Name("__array", ast.Load()), [n], [])
        def visit_BinOp(self, n):
            self.generic_visit(n)
            return ast.Call(ast.Name("__matmul", ast.Load()), [n.left, n.right], []) if isinstance(n.op, ast.MatMult) else n
        def visit_BoolOp(self, n):
            self.generic_visit(n)
            f = "__and" if isinstance(n.op, ast.And) else "__or"
            r = n.values[0]
            for x in n.values[1:]: r = ast.Call(ast.Name(f, ast.Load()), [r, x], [])
            return r
        def visit_UnaryOp(self, n):
            self.generic_visit(n)
            return ast.Call(ast.Name("__not", ast.Load()), [n.operand], []) if isinstance(n.op, ast.Not) else n
    return ast.fix_missing_locations(Rewrite().visit(node))


def run(text):
    import ast
    env = {k: getattr(np, k) for k in SAME} | SHIMS
    env |= dict(__array=array, __and=truth(np.logical_and), __or=truth(np.logical_or), __not=np.logical_not)
    env["len"], env["range"], env["zip"] = len, range, zip
    exec(compile(literal(ast.parse(text)), "case", "exec"), env)
    return np.asarray(env["x"])


def main():
    out = ["// Written by tools/vial_values.py: what NumPy gives. Do not edit; add to CASES there.", ""]
    out.append("static const char* vial_values_prelude =")
    out += [f'    "{l}\\n"' for l in PRELUDE.splitlines()]
    out[-1] += ";"
    out += ["", "// The script, the kind of the value (float, int, bool), its dimensions and its values, row-major", "static const vial_value_case_t vial_value_cases[] = {"]
    count = 0
    for line in CASES.splitlines():
        if line.startswith("#"):
            out.append("    //" + line[1:])
            continue
        text = line if "x = " in line else "x = " + line
        x = run(PRELUDE + text)
        kind = {"f": "f", "i": "i", "b": "b"}[x.dtype.kind]
        text = text.replace("; ", "\\n")
        dims = ", ".join(map(str, x.shape)) or "0"
        vals = ", ".join(repr(float(f"{y:.9g}")) if kind == "f" else str(int(y)) for y in x.ravel())
        assert x.ndim <= 3 and 0 < x.size <= 36, line
        out.append(f'    {{"{text}\\n", \'{kind}\', {x.ndim}, {{{dims}}}, {{{vals}}}}},')
        count += 1
    out += ["};", ""]
    path = pathlib.Path(__file__).resolve().parent.parent / "unittest" / "vial_values.inl"
    path.write_text("\n".join(out), encoding="utf-8", newline="\n")
    print(f"{count} cases in {path}")


main()
