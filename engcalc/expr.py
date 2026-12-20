"""Evaluates math expressions typed by the user SAFELY.

Calling `eval()` directly would let an expression run anything on the computer. Here the
expression is parsed first (ast) and only numbers, + - * / **, allowed functions and
variable names are accepted.
"""
import ast
import math

ALLOWED_FUNCTIONS = {
    "sin": math.sin, "cos": math.cos, "tan": math.tan, "exp": math.exp, "log": math.log,
    "ln": math.log, "sqrt": math.sqrt, "abs": abs, "asin": math.asin, "acos": math.acos,
    "atan": math.atan, "sinh": math.sinh, "cosh": math.cosh, "tanh": math.tanh,
}
CONSTANTS = {"pi": math.pi, "e": math.e}
ALLOWED_NODES = (ast.Expression, ast.BinOp, ast.UnaryOp, ast.Constant, ast.Name, ast.Load,
                 ast.Call, ast.Add, ast.Sub, ast.Mult, ast.Div, ast.Pow, ast.USub, ast.UAdd, ast.Mod)


def compile_expr(text: str, variables=("t", "y")):
    """Checks the expression and turns it into a function f(**values). '^' is also accepted as power."""
    tree = ast.parse(text.replace("^", "**"), mode="eval")
    for node in ast.walk(tree):
        if not isinstance(node, ALLOWED_NODES):
            raise ValueError(f"Not allowed in an expression: {type(node).__name__}")
        if isinstance(node, ast.Name) and node.id not in ALLOWED_FUNCTIONS and node.id not in CONSTANTS \
                and node.id not in variables:
            raise ValueError(f"Unknown name: {node.id} (available: {', '.join(variables)})")
        if isinstance(node, ast.Call) and not (isinstance(node.func, ast.Name) and node.func.id in ALLOWED_FUNCTIONS):
            raise ValueError("Only the allowed math functions can be called")
    code = compile(tree, "<expr>", "eval")
    env = {"__builtins__": {}, **ALLOWED_FUNCTIONS, **CONSTANTS}

    def f(**values):
        return eval(code, env, values)       # the tree was checked above
    return f
