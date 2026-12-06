"""
MC-GRPO: Median-Centric Group Relative Policy Optimization
Advantage = (Reward - Median(Rewards)) / StdDev(Rewards)
"""

import torch
import torch.nn as nn
import numpy as np
from typing import List, Dict, Optional, Tuple
from collections import deque

class MCGRPOOptimizer:
    """
    Median-Centric Group Relative Policy Optimization
    """
    
    def __init__(self, policy_model: nn.Module, lr: float = 1e-4, 
                 epsilon: float = 0.2, kl_coef: float = 0.01,
                 group_size: int = 8, gamma: float = 0.99):
        self.policy = policy_model
        self.epsilon = epsilon
        self.kl_coef = kl_coef
        self.group_size = group_size
        self.gamma = gamma
        
        # Optimizer for LoRA parameters only
        self.optimizer = torch.optim.AdamW(
            filter(lambda p: p.requires_grad, self.policy.parameters()),
            lr=lr,
            weight_decay=0.01
        )
        
        # Experience buffer
        self.buffer = deque(maxlen=10000)
    
    def compute_advantage(self, rewards: List[float]) -> torch.Tensor:
        """
        Compute median-centric advantages
        A_i = (R_i - Median(R)) / StdDev(R)
        """
        rewards_t = torch.tensor(rewards, dtype=torch.float32)
        median = torch.median(rewards_t)
        std = rewards_t.std() + 1e-8
        advantages = (rewards_t - median) / std
        return advantages
    
    def compute_kl_penalty(self, old_logits: torch.Tensor, 
                           new_logits: torch.Tensor) -> torch.Tensor:
        """KL divergence between old and new policies"""
        old_probs = torch.softmax(old_logits, dim=-1)
        new_probs = torch.softmax(new_logits, dim=-1)
        kl = torch.sum(old_probs * (torch.log(old_probs + 1e-8) - 
                                    torch.log(new_probs + 1e-8)), dim=-1)
        return kl.mean()
    
    def train_step(self, states: List[np.ndarray], 
                   actions: List[np.ndarray],
                   rewards: List[float],
                   old_logits: torch.Tensor) -> Dict[str, float]:
        """
        One MC-GRPO training step
        """
        # Convert to tensors
        states_t = torch.tensor(np.array(states), dtype=torch.float32)
        actions_t = torch.tensor(np.array(actions), dtype=torch.float32)
        rewards_t = torch.tensor(rewards, dtype=torch.float32)
        
        # Forward pass
        new_logits = self.policy(states_t)
        new_probs = torch.softmax(new_logits, dim=-1)
        old_probs = torch.softmax(old_logits, dim=-1)
        
        # Compute advantages (median-based)
        advantages = self.compute_advantage(rewards)
        
        # Policy ratio
        ratio = (new_probs / (old_probs + 1e-8)).mean(dim=-1)
        
        # Clipped objective
        clip_loss = torch.min(
            ratio * advantages,
            torch.clamp(ratio, 1 - self.epsilon, 1 + self.epsilon) * advantages
        )
        
        # KL penalty
        kl_penalty = self.compute_kl_penalty(old_logits, new_logits)
        
        # Total loss
        loss = -clip_loss.mean() + self.kl_coef * kl_penalty
        
        # Backprop
        self.optimizer.zero_grad()
        loss.backward()
        torch.nn.utils.clip_grad_norm_(self.policy.parameters(), max_norm=1.0)
        self.optimizer.step()
        
        return {
            'loss': loss.item(),
            'mean_reward': rewards_t.mean().item(),
            'mean_advantage': advantages.mean().item(),
            'kl_penalty': kl_penalty.item()
        }
    
    def generate_candidates(self, num_candidates: int) -> List:
        """Generate candidate imputation outputs"""
        candidates = []
        for _ in range(num_candidates):
            # Generate candidate using current policy
            candidate = self.policy.generate()
            candidates.append(candidate)
        return candidates
    
    def optimize(self, num_iterations: int = 100, 
                 target_reward: float = 0.8) -> List[Dict]:
        """
        Main optimization loop
        """
        metrics = []
        
        for iteration in range(num_iterations):
            # Generate candidates
            candidates = self.generate_candidates(self.group_size)
            
            # Evaluate candidates (rewards should be computed by RewardEngine)
            rewards = [c['reward'] for c in candidates]
            
            # Store in buffer
            for c in candidates:
                self.buffer.append(c)
            
            # Training step
            if len(self.buffer) >= self.group_size:
                batch = self.sample_batch()
                stats = self.train_step(*batch)
                metrics.append(stats)
                
                # Check convergence
                if stats['mean_reward'] >= target_reward:
                    print(f"✅ Target reward achieved at iteration {iteration}")
                    break
            
            if iteration % 10 == 0:
                print(f"Iteration {iteration}: mean reward = {np.mean(rewards):.4f}")
        
        return metrics
    
    def sample_batch(self) -> Tuple:
        """Sample a batch from the experience buffer"""
        batch_size = min(self.group_size, len(self.buffer))
        batch = np.random.choice(list(self.buffer), batch_size)
        
        states = [b['state'] for b in batch]
        actions = [b['action'] for b in batch]
        rewards = [b['reward'] for b in batch]
        old_logits = [b['logits'] for b in batch]
        
        return states, actions, rewards, torch.stack(old_logits)
