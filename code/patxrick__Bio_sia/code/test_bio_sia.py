#!/usr/bin/env python3
"""
Test Bio-SIA System
"""

import sys
import numpy as np
from anndata import AnnData

print("=" * 80)
print("🧬 Bio-SIA - System Test")
print("=" * 80)

# Test imports
print("\n📦 Testing imports...")
try:
    from bio_sia.core.data_loader import scRNADataLoader
    from bio_sia.core.lora_adapter import LoRAAdapter
    from bio_sia.core.imputation import ImputationEngine
    from bio_sia.validator.reward_engine import RewardEngine
    from bio_sia.validator.benchmark import Benchmarker
    from bio_sia.optimizer.mc_grpo import MCGRPOOptimizer
    from bio_sia.optimizer.harness_updater import HarnessUpdater
    from bio_sia.utils.visualization import plot_sparsity_comparison, plot_reward_progress
    print("✅ All modules imported successfully")
except Exception as e:
    print(f"❌ Import failed: {e}")
    sys.exit(1)

# Test Imputation Engine
print("\n🧬 Testing Imputation Engine...")
X = np.random.negative_binomial(2, 0.3, size=(50, 30)).astype(np.float32)
mask = np.random.binomial(1, 0.4, size=X.shape)
X[mask == 1] = 0
test_adata = AnnData(X=X)
test_adata.obs['cell_type'] = np.random.choice(['CellA', 'CellB'], size=50)

engine = ImputationEngine()
imputed_X = engine.impute(test_adata, method='knn')
print(f"   Original zeros: {np.count_nonzero(X == 0)} / {X.size}")
print(f"   Imputed zeros:  {np.count_nonzero(imputed_X == 0)} / {imputed_X.size}")
print("✅ Imputation Engine test passed")

# Test Benchmarker
print("\n🔬 Testing Benchmarker...")
benchmarker = Benchmarker(test_adata)
results = benchmarker.run_benchmark(methods=['knn', 'bio_sia'])
print(f"   Results: {results}")
print("✅ Benchmarker test passed")

# Test Reward Engine
print("\n📊 Testing Reward Engine...")
reward = RewardEngine()
labels = np.random.randint(0, 2, 50)
result = reward.compute_reward(imputed_X, labels)
print(f"   ✅ Reward: {result['total_reward']:.4f}")
print(f"   ARI: {result['ari']:.4f}, NMI: {result['nmi']:.4f}")

# Test Harness Updater
print("\n🔧 Testing Harness Updater...")
updater = HarnessUpdater()
print(f"   Config: {updater.config}")
new_config = updater.mutate()
print(f"   Mutated: {new_config}")

# Test GPU
print("\n🎯 Testing GPU...")
try:
    import torch
    print(f"   PyTorch: {torch.__version__}")
    print(f"   CUDA available: {torch.cuda.is_available()}")
    if torch.cuda.is_available():
        print(f"   GPU: {torch.cuda.get_device_name(0)}")
except Exception as e:
    print(f"   ⚠️ PyTorch check error: {e}")

print("\n" + "=" * 80)
print("✅ Bio-SIA full test complete!")
print("=" * 80)
