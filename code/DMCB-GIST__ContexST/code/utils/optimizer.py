import torch
from torch.optim import Optimizer
import math


def get_optimizer(model_parameters, config):
    """
    Get optimizer based on config

    Args:
        model_parameters: model parameters to optimize
        config: configuration dict with optimizer settings

    Returns:
        optimizer instance
    """
    optimizer_name = config.get('optimizer', 'adam').lower()
    lr = config.get('lr', 1e-3)
    weight_decay = config.get('weight_decay', 0.0)

    if optimizer_name == 'adam':
        return torch.optim.Adam(
            model_parameters,
            lr=lr,
            betas=(config.get('beta1', 0.9), config.get('beta2', 0.999)),
            eps=config.get('eps', 1e-8),
            weight_decay=weight_decay
        )

    elif optimizer_name == 'adamw':
        return torch.optim.AdamW(
            model_parameters,
            lr=lr,
            betas=(config.get('beta1', 0.9), config.get('beta2', 0.999)),
            eps=config.get('eps', 1e-8),
            weight_decay=weight_decay
        )

    elif optimizer_name == 'sgd':
        return torch.optim.SGD(
            model_parameters,
            lr=lr,
            momentum=config.get('momentum', 0.9),
            weight_decay=weight_decay,
            nesterov=config.get('nesterov', False)
        )

    elif optimizer_name == 'rmsprop':
        return torch.optim.RMSprop(
            model_parameters,
            lr=lr,
            alpha=config.get('alpha', 0.99),
            eps=config.get('eps', 1e-8),
            weight_decay=weight_decay,
            momentum=config.get('momentum', 0.0)
        )

    elif optimizer_name == 'adagrad':
        return torch.optim.Adagrad(
            model_parameters,
            lr=lr,
            lr_decay=config.get('lr_decay', 0.0),
            weight_decay=weight_decay,
            eps=config.get('eps', 1e-10)
        )

    elif optimizer_name == 'adadelta':
        return torch.optim.Adadelta(
            model_parameters,
            lr=lr,
            rho=config.get('rho', 0.9),
            eps=config.get('eps', 1e-6),
            weight_decay=weight_decay
        )

    elif optimizer_name == 'radam':
        return RAdam(
            model_parameters,
            lr=lr,
            betas=(config.get('beta1', 0.9), config.get('beta2', 0.999)),
            eps=config.get('eps', 1e-8),
            weight_decay=weight_decay
        )

    elif optimizer_name == 'lamb':
        return LAMB(
            model_parameters,
            lr=lr,
            betas=(config.get('beta1', 0.9), config.get('beta2', 0.999)),
            eps=config.get('eps', 1e-8),
            weight_decay=weight_decay
        )

    elif optimizer_name == 'adabelief':
        return AdaBelief(
            model_parameters,
            lr=lr,
            betas=(config.get('beta1', 0.9), config.get('beta2', 0.999)),
            eps=config.get('eps', 1e-16),
            weight_decay=weight_decay,
            weight_decouple=config.get('weight_decouple', True),
            rectify=config.get('rectify', True)
        )

    else:
        raise ValueError(f"Unknown optimizer: {optimizer_name}")


class RAdam(Optimizer):
    def __init__(self, params, lr=1e-3, betas=(0.9, 0.999), eps=1e-8, weight_decay=0):
        if lr <= 0.0:
            raise ValueError(f"Invalid learning rate: {lr}")
        if eps < 0.0:
            raise ValueError(f"Invalid epsilon value: {eps}")
        if not 0.0 <= betas[0] < 1.0:
            raise ValueError(f"Invalid beta parameter at index 0: {betas[0]}")
        if not 0.0 <= betas[1] < 1.0:
            raise ValueError(f"Invalid beta parameter at index 1: {betas[1]}")

        defaults = dict(lr=lr, betas=betas, eps=eps, weight_decay=weight_decay)
        super(RAdam, self).__init__(params, defaults)

    def step(self, closure=None):
        loss = None
        if closure is not None:
            loss = closure()

        for group in self.param_groups:
            for p in group['params']:
                if p.grad is None:
                    continue
                grad = p.grad.data
                if grad.is_sparse:
                    raise RuntimeError('RAdam does not support sparse gradients')

                state = self.state[p]

                if len(state) == 0:
                    state['step'] = 0
                    state['exp_avg'] = torch.zeros_like(p.data)
                    state['exp_avg_sq'] = torch.zeros_like(p.data)

                exp_avg, exp_avg_sq = state['exp_avg'], state['exp_avg_sq']
                beta1, beta2 = group['betas']
                state['step'] += 1

                exp_avg.mul_(beta1).add_(grad, alpha=1 - beta1)
                exp_avg_sq.mul_(beta2).addcmul_(grad, grad, value=1 - beta2)

                bias_correction1 = 1 - beta1 ** state['step']
                bias_correction2 = 1 - beta2 ** state['step']

                rho_inf = 2 / (1 - beta2) - 1
                rho_t = rho_inf - 2 * state['step'] * (beta2 ** state['step']) / bias_correction2

                if rho_t > 5:
                    rect = math.sqrt(((rho_t - 4) * (rho_t - 2) * rho_inf) / ((rho_inf - 4) * (rho_inf - 2) * rho_t))
                    adaptive_lr = group['lr'] * rect / bias_correction1
                    denom = exp_avg_sq.sqrt().add_(group['eps'])
                    step_size = adaptive_lr
                    p.data.addcdiv_(exp_avg, denom, value=-step_size)
                else:
                    step_size = group['lr'] / bias_correction1
                    p.data.add_(exp_avg, alpha=-step_size)

                # Weight decay
                if group['weight_decay'] != 0:
                    p.data.add_(p.data, alpha=-group['lr'] * group['weight_decay'])

        return loss


class LAMB(Optimizer):
    def __init__(self, params, lr=1e-3, betas=(0.9, 0.999), eps=1e-8, weight_decay=0.01):
        if lr <= 0.0:
            raise ValueError(f"Invalid learning rate: {lr}")
        if eps < 0.0:
            raise ValueError(f"Invalid epsilon value: {eps}")
        if not 0.0 <= betas[0] < 1.0:
            raise ValueError(f"Invalid beta parameter at index 0: {betas[0]}")
        if not 0.0 <= betas[1] < 1.0:
            raise ValueError(f"Invalid beta parameter at index 1: {betas[1]}")

        defaults = dict(lr=lr, betas=betas, eps=eps, weight_decay=weight_decay)
        super(LAMB, self).__init__(params, defaults)

    def step(self, closure=None):
        loss = None
        if closure is not None:
            loss = closure()

        for group in self.param_groups:
            for p in group['params']:
                if p.grad is None:
                    continue
                grad = p.grad.data
                if grad.is_sparse:
                    raise RuntimeError('LAMB does not support sparse gradients')

                state = self.state[p]

                if len(state) == 0:
                    state['step'] = 0
                    state['exp_avg'] = torch.zeros_like(p.data)
                    state['exp_avg_sq'] = torch.zeros_like(p.data)

                exp_avg, exp_avg_sq = state['exp_avg'], state['exp_avg_sq']
                beta1, beta2 = group['betas']
                state['step'] += 1

                exp_avg.mul_(beta1).add_(grad, alpha=1 - beta1)
                exp_avg_sq.mul_(beta2).addcmul_(grad, grad, value=1 - beta2)

                bias_correction1 = 1 - beta1 ** state['step']
                bias_correction2 = 1 - beta2 ** state['step']

                step_size = group['lr'] * math.sqrt(bias_correction2) / bias_correction1

                weight_norm = p.data.norm(2)

                adam_step = exp_avg / (exp_avg_sq.sqrt().add(group['eps']))

                if group['weight_decay'] != 0:
                    adam_step.add_(p.data, alpha=group['weight_decay'])

                adam_norm = adam_step.norm(2)

                if weight_norm == 0 or adam_norm == 0:
                    trust_ratio = 1
                else:
                    trust_ratio = weight_norm / adam_norm

                state['weight_norm'] = weight_norm
                state['adam_norm'] = adam_norm
                state['trust_ratio'] = trust_ratio

                p.data.add_(adam_step, alpha=-step_size * trust_ratio)

        return loss


class AdaBelief(Optimizer):
    def __init__(self, params, lr=1e-3, betas=(0.9, 0.999), eps=1e-16,
                 weight_decay=0, weight_decouple=True, rectify=True):
        if lr <= 0.0:
            raise ValueError(f"Invalid learning rate: {lr}")
        if eps < 0.0:
            raise ValueError(f"Invalid epsilon value: {eps}")
        if not 0.0 <= betas[0] < 1.0:
            raise ValueError(f"Invalid beta parameter at index 0: {betas[0]}")
        if not 0.0 <= betas[1] < 1.0:
            raise ValueError(f"Invalid beta parameter at index 1: {betas[1]}")

        defaults = dict(lr=lr, betas=betas, eps=eps, weight_decay=weight_decay,
                       weight_decouple=weight_decouple, rectify=rectify)
        super(AdaBelief, self).__init__(params, defaults)

    def step(self, closure=None):
        loss = None
        if closure is not None:
            loss = closure()

        for group in self.param_groups:
            for p in group['params']:
                if p.grad is None:
                    continue

                grad = p.grad.data
                if grad.is_sparse:
                    raise RuntimeError('AdaBelief does not support sparse gradients')

                state = self.state[p]

                if len(state) == 0:
                    state['step'] = 0
                    state['exp_avg'] = torch.zeros_like(p.data)
                    state['exp_avg_var'] = torch.zeros_like(p.data)

                exp_avg, exp_avg_var = state['exp_avg'], state['exp_avg_var']
                beta1, beta2 = group['betas']
                state['step'] += 1

                exp_avg.mul_(beta1).add_(grad, alpha=1 - beta1)

                grad_residual = grad - exp_avg
                exp_avg_var.mul_(beta2).addcmul_(grad_residual, grad_residual, value=1 - beta2)

                bias_correction1 = 1 - beta1 ** state['step']
                bias_correction2 = 1 - beta2 ** state['step']

                if group['rectify']:
                    rho_inf = 2 / (1 - beta2) - 1
                    rho_t = rho_inf - 2 * state['step'] * (beta2 ** state['step']) / bias_correction2

                    if rho_t > 5:
                        rect = math.sqrt(((rho_t - 4) * (rho_t - 2) * rho_inf) /
                                       ((rho_inf - 4) * (rho_inf - 2) * rho_t))
                        adaptive_lr = group['lr'] * rect / bias_correction1
                        denom = (exp_avg_var.sqrt() / math.sqrt(bias_correction2)).add_(group['eps'])
                        p.data.addcdiv_(exp_avg, denom, value=-adaptive_lr)
                    else:
                        p.data.add_(exp_avg, alpha=-group['lr'] / bias_correction1)
                else:
                    step_size = group['lr'] / bias_correction1
                    bias_correction2_sqrt = math.sqrt(bias_correction2)
                    denom = (exp_avg_var.sqrt() / bias_correction2_sqrt).add_(group['eps'])
                    p.data.addcdiv_(exp_avg, denom, value=-step_size)

                if group['weight_decay'] != 0:
                    if group['weight_decouple']:
                        p.data.add_(p.data, alpha=-group['lr'] * group['weight_decay'])
                    else:
                        p.data.add_(p.data, alpha=-group['weight_decay'])

        return loss
