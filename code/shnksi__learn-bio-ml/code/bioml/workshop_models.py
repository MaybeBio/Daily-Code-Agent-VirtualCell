"""Dispatch a reader recipe to the same 16 experiments used by the CLI."""
import ast
from functools import partial
import math
import operator
from types import SimpleNamespace

import torch
import torch.nn.functional as F

from course import LABS, run


def expression(source, names, functions):
    """Compile only named tensor operations and arithmetic into differentiable calls."""
    try:
        tree = ast.parse(source, mode="eval")
    except SyntaxError as error:
        raise ValueError("Check the expression's parentheses and operators.") from error
    if len(list(ast.walk(tree))) > 48:
        raise ValueError("Use a shorter tensor expression.")
    ops = {
        ast.Add: operator.add, ast.Sub: operator.sub, ast.Mult: operator.mul,
        ast.Div: operator.truediv, ast.MatMult: operator.matmul,
    }

    def build(node):
        if isinstance(node, ast.Name) and node.id in names:
            return lambda env: env[node.id]
        if isinstance(node, ast.Constant) and type(node.value) in (int, float) and abs(node.value) <= 100:
            return lambda env: node.value
        if isinstance(node, ast.BinOp) and type(node.op) in ops:
            left, right = build(node.left), build(node.right)
            op = ops[type(node.op)]
            return lambda env: op(left(env), right(env))
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id in functions and not node.keywords:
            fn, arity = functions[node.func.id]
            if len(node.args) != arity:
                raise ValueError(f"{node.func.id} expects {arity} argument(s).")
            args = [build(arg) for arg in node.args]
            return lambda env: fn(*(arg(env) for arg in args))
        raise ValueError("Use only the variables, tensor functions and operators listed in the workshop.")

    evaluate = build(tree.body)
    return lambda *args: evaluate(dict(zip(names, args, strict=True)))


def compile_component(unit, source):
    if unit == "03":
        functions = {
            "mean": (torch.mean, 1), "square": (torch.square, 1),
            "sigmoid": (torch.sigmoid, 1), "bce_logits": (F.binary_cross_entropy_with_logits, 2),
        }
        fn = expression(source, ("z", "y"), functions)
        z = torch.tensor([.2, -.7, .3], requires_grad=True)
        probe = fn(z, torch.tensor([1., 0., 1.]))
        if not isinstance(probe, torch.Tensor) or probe.shape != () or not probe.requires_grad:
            raise ValueError("Return one scalar loss that depends on the logits z.")
        grad = torch.autograd.grad(probe, z)[0]
    else:
        fn = expression(source, ("scores", "v", "width"), {"sqrt": (math.sqrt, 1), "softmax": (lambda x: x.softmax(-1), 1)})
        v = torch.arange(30, dtype=torch.float32).reshape(2, 3, 5).requires_grad_()
        probe = fn(torch.ones(2, 3, 3), v, 5)
        if not isinstance(probe, torch.Tensor) or probe.shape != v.shape or not probe.requires_grad:
            raise ValueError("Return one value vector per token with shape [batch, tokens, width].")
        grad = torch.autograd.grad(probe.sum(), v)[0]
    if not torch.isfinite(probe).all() or not torch.isfinite(grad).all():
        raise ValueError("The expression produced a non-finite value or derivative on the check batch.")
    return fn


def train(recipe, folder):
    unit = recipe["unit"]
    idx = int(unit)
    name, experiment = LABS[idx - 1]
    settings = dict(recipe["settings"])
    if unit == "03" and recipe.get("expression"):
        settings["loss_fn"] = compile_component(unit, recipe["expression"])
    if unit == "06" and settings.get("mixing") == "attention" and recipe.get("expression"):
        # Only override default multi-head RoPE SDPA when the learner edits the expression away from default
        default_expr = "softmax(scores / sqrt(width)) @ v"
        if recipe["expression"].strip() != default_expr:
            settings["combine"] = compile_component(unit, recipe["expression"])
    args = SimpleNamespace(lab=idx, seed=recipe["seed"], epochs=recipe["epochs"], device=recipe["device"], out=folder)
    return run(args, (name, partial(experiment, **settings)))
