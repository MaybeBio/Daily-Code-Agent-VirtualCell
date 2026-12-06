# Core Architecture

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [alphaapollo/__init__.py](alphaapollo/__init__.py)
- [alphaapollo/core/__init__.py](alphaapollo/core/__init__.py)

</details>



This document describes the core architectural components of AlphaApollo, focusing on the initialization system, module organization, and integration infrastructure that underlies all workflows. The core architecture provides module aliasing, compatibility patching, and the foundational abstractions that enable the test, sft, rl, and evo workflows to function.

For detailed information about specific subsystems, see:
- Module aliasing mechanisms: [Module Aliasing System](#4.1)
- Type compatibility and patching details: [Compatibility and Patching Layer](#4.2)
- Environment system architecture: [Environment System](#5)
- Workflow implementations: [Workflows](#3)

## Core Package Organization

AlphaApollo's core is organized into several key layers:

```mermaid
graph TB
    subgraph "alphaapollo Package"
        INIT["alphaapollo/__init__.py<br/>Public API exports"]
    end
    
    subgraph "alphaapollo/core"
        CORE_INIT["core/__init__.py<br/>Initialization & Aliasing"]
        GEN["core/generation/"]
    end
    
    subgraph "core/generation"
        VERL_PKG["generation/verl/<br/>verl subsystem"]
        MTR_PKG["generation/multi_turn_rollout/<br/>Multi-turn RL infrastructure"]
    end
    
    subgraph "Workflows Layer"
        WF_TEST["workflows/test.py"]
        WF_SFT["workflows/sft.py"]
        WF_RL["workflows/rl.py"]
        WF_EVO["workflows/evo.py"]
    end
    
    subgraph "Environments Layer"
        ENV_PKG["environments/"]
        TRAIN_ENV["informal_math_training/"]
        EVOLVE_ENV["informal_math_evolving/"]
    end
    
    INIT -->|"imports"| WF_TEST
    INIT -->|"imports"| WF_SFT
    INIT -->|"imports"| WF_RL
    INIT -->|"imports"| WF_EVO
    
    WF_TEST -->|"uses"| CORE_INIT
    WF_SFT -->|"uses"| CORE_INIT
    WF_RL -->|"uses"| CORE_INIT
    WF_EVO -->|"uses"| CORE_INIT
    
    CORE_INIT -->|"initializes"| VERL_PKG
    CORE_INIT -->|"aliases"| MTR_PKG
    
    WF_TEST -->|"creates"| ENV_PKG
    WF_SFT -->|"creates"| ENV_PKG
    WF_RL -->|"creates"| ENV_PKG
    WF_EVO -->|"creates"| ENV_PKG
    
    ENV_PKG --> TRAIN_ENV
    ENV_PKG --> EVOLVE_ENV
```

**Sources:** [alphaapollo/__init__.py:1-5](), [alphaapollo/core/__init__.py:1-273]()

The package has three primary layers:

| Layer | Location | Purpose |
|-------|----------|---------|
| Public API | `alphaapollo/__init__.py` | Exports workflow entry points |
| Core Infrastructure | `alphaapollo/core/__init__.py` | Module aliasing, initialization, compatibility |
| Generation Subsystems | `alphaapollo/core/generation/` | Contains verl and multi_turn_rollout packages |
| Workflows | `alphaapollo/workflows/` | Implements test, sft, rl, evo patterns |
| Environments | `alphaapollo/environments/` | Training and evolving environment implementations |

## Module Aliasing System Overview

The core architecture implements a sophisticated module aliasing system to ensure that the `verl` subsystem and `multi_turn_rollout` packages can be imported via multiple paths while maintaining object identity. This is critical for distributed Ray-based execution where different code paths may import modules differently.

### Import Path Mappings

```mermaid
graph LR
    subgraph "Physical Location"
        PHYS_VERL["alphaapollo/core/generation/verl/"]
        PHYS_MTR["alphaapollo/core/generation/multi_turn_rollout/"]
    end
    
    subgraph "Import Paths for verl"
        PATH1["verl"]
        PATH2["alphaapollo.core.verl"]
        PATH3["alphaapollo.core.generation.verl"]
    end
    
    subgraph "Import Paths for multi_turn_rollout"
        MTR1["alphaapollo.core.multi_turn_rollout"]
        MTR2["alphaapollo.core.generation.multi_turn_rollout"]
    end
    
    subgraph "sys.modules Registry"
        SINGLE_VERL["Single Module Object<br/>for verl"]
        SINGLE_MTR["Single Module Object<br/>for multi_turn_rollout"]
    end
    
    PATH1 -->|"all map to"| SINGLE_VERL
    PATH2 -->|"all map to"| SINGLE_VERL
    PATH3 -->|"all map to"| SINGLE_VERL
    
    MTR1 -->|"both map to"| SINGLE_MTR
    MTR2 -->|"both map to"| SINGLE_MTR
    
    SINGLE_VERL -.->|"backed by"| PHYS_VERL
    SINGLE_MTR -.->|"backed by"| PHYS_MTR
```

**Sources:** [alphaapollo/core/__init__.py:10-61](), [alphaapollo/core/__init__.py:256-269]()

The aliasing system ensures that regardless of which import path is used, all references point to the same module object in `sys.modules`. This prevents type identity issues where `verl.protocol.DataProto` imported via one path would not be recognized as the same type when imported via another path.

## Initialization Sequence

The core initialization occurs when `alphaapollo.core` is first imported, typically when any workflow starts. The `ensure_verl_alias()` function executes automatically if `pkg_resources` is available.

### Initialization Flow

```mermaid
sequenceDiagram
    participant Import as "Import Statement"
    participant CoreInit as "core/__init__.py"
    participant SysModules as "sys.modules"
    participant Patching as "Patching Functions"
    
    Import->>CoreInit: import alphaapollo.core
    CoreInit->>CoreInit: ensure_verl_alias()
    
    Note over CoreInit: Step 1: Create Placeholders
    CoreInit->>SysModules: placeholder for 'verl'
    CoreInit->>SysModules: placeholder for 'alphaapollo.core.verl'
    
    Note over CoreInit: Step 2: Import Real Package
    CoreInit->>CoreInit: import_module('alphaapollo.core.generation.verl')
    
    Note over CoreInit: Step 3: Overwrite Aliases
    CoreInit->>SysModules: sys.modules['verl'] = real_pkg
    CoreInit->>SysModules: sys.modules['alphaapollo.core.verl'] = real_pkg
    
    Note over CoreInit: Step 4: Inject Submodules
    CoreInit->>CoreInit: import verl.utils.hdfs_io
    CoreInit->>CoreInit: import verl.utils.torch_functional
    
    Note over CoreInit: Step 5: Setup multi_turn_rollout
    CoreInit->>CoreInit: _ensure_multi_turn_rollout_alias()
    
    Note over CoreInit: Step 6: Protocol Module Consistency
    CoreInit->>SysModules: Unify verl.protocol across paths
    
    Note over CoreInit: Step 7: Apply Patches
    CoreInit->>Patching: _patch_verl_type_guards()
    Patching->>Patching: Patch DataProto functions
    Patching->>Patching: _patch_worker_group_dispatch_compat()
    
    CoreInit-->>Import: Initialization complete
```

**Sources:** [alphaapollo/core/__init__.py:10-61](), [alphaapollo/core/__init__.py:271-273]()

The initialization follows a specific order:

1. **Placeholder Creation** [alphaapollo/core/__init__.py:13-25](): Create empty module objects to prevent import errors
2. **Real Import** [alphaapollo/core/__init__.py:28-32](): Import actual package from physical location
3. **Alias Binding** [alphaapollo/core/__init__.py:30-31](): Bind all import paths to single module object
4. **Submodule Injection** [alphaapollo/core/__init__.py:36-40](): Pre-import critical submodules
5. **multi_turn_rollout Setup** [alphaapollo/core/__init__.py:43](): Create aliases for rollout infrastructure
6. **Protocol Consistency** [alphaapollo/core/__init__.py:48-57](): Ensure protocol module identity across paths
7. **Type Guard Patching** [alphaapollo/core/__init__.py:60](): Apply compatibility patches

## Key Components

### ensure_verl_alias Function

The `ensure_verl_alias()` function is the entry point for core initialization. It orchestrates the entire aliasing and patching process.

**Function signature and location:** [alphaapollo/core/__init__.py:10-61]()

**Key responsibilities:**
- Creates placeholder modules to prevent import errors during nested imports
- Imports the real `verl` package from `alphaapollo.core.generation.verl`
- Binds multiple import paths to the same module object in `sys.modules`
- Pre-imports utility submodules before they are needed by downstream code
- Ensures `verl.protocol` module identity is consistent
- Invokes patching functions for type compatibility

### Module Identity Management

```mermaid
graph TB
    subgraph "Module Identity Problem"
        IMPORT1["Code Path A:<br/>from verl.protocol import DataProto"]
        IMPORT2["Code Path B:<br/>from alphaapollo.core.generation.verl.protocol import DataProto"]
        PROBLEM["isinstance(obj, DataProto)<br/>may fail if imported via different paths"]
    end
    
    subgraph "Solution: Unified sys.modules"
        REGISTER["sys.modules unification<br/>lines 48-57"]
        RESULT["All import paths resolve to<br/>same module object"]
    end
    
    subgraph "Additional Protections"
        NORMALIZE["_normalize_dataproto_like()<br/>Duck typing fallback"]
        ENUM_COMPAT["Enum name-based matching<br/>for Dispatch/Execute enums"]
    end
    
    IMPORT1 --> PROBLEM
    IMPORT2 --> PROBLEM
    PROBLEM --> REGISTER
    REGISTER --> RESULT
    
    RESULT --> NORMALIZE
    RESULT --> ENUM_COMPAT
```

**Sources:** [alphaapollo/core/__init__.py:48-57](), [alphaapollo/core/__init__.py:73-78](), [alphaapollo/core/__init__.py:213-216]()

The core architecture solves the module identity problem through three mechanisms:

1. **sys.modules Unification** [alphaapollo/core/__init__.py:48-57](): All import paths point to the same module object
2. **Duck Typing Fallback** [alphaapollo/core/__init__.py:73-78](): `_normalize_dataproto_like()` uses structural typing when isinstance fails
3. **Enum Name Matching** [alphaapollo/core/__init__.py:213-216](), [alphaapollo/core/__init__.py:228-231](): Accept enums with matching names but different class identities

## Compatibility Layer Architecture

The compatibility layer patches several critical functions to handle objects that may come from different import paths. This is essential in distributed environments where Ray workers may have different import histories.

### Patched Components

| Component | Function | Purpose | Location |
|-----------|----------|---------|----------|
| Protocol | `pad_dataproto_to_divisor` | Normalize DataProto before padding | [lines 80-87]() |
| Decorator | `_split_args_kwargs_data_proto` | Normalize args/kwargs before splitting | [lines 103-112]() |
| Decorator | `_split_args_kwargs_data_proto_with_auto_padding` | Normalize with auto-padding | [lines 114-123]() |
| Decorator | `dispatch_dp_compute_data_proto` | Dispatch with capability checks | [lines 125-146]() |
| Decorator | `collect_dp_compute_data_proto` | Collect and normalize results | [lines 148-172]() |
| WorkerGroup | `_bind_worker_method` | Accept enums from aliased modules | [lines 194-253]() |

**Sources:** [alphaapollo/core/__init__.py:63-175](), [alphaapollo/core/__init__.py:177-254]()

### Patching Strategy

```mermaid
graph TD
    subgraph "Original Functions"
        ORIG_PAD["pad_dataproto_to_divisor"]
        ORIG_SPLIT["_split_args_kwargs_data_proto"]
        ORIG_DISPATCH["dispatch_dp_compute_data_proto"]
        ORIG_COLLECT["collect_dp_compute_data_proto"]
        ORIG_BIND["WorkerGroup._bind_worker_method"]
    end
    
    subgraph "Wrapper Functions"
        WRAP_PAD["Wrapped: normalize then pad"]
        WRAP_SPLIT["Wrapped: normalize args/kwargs then split"]
        WRAP_DISPATCH["Wrapped: capability check then dispatch"]
        WRAP_COLLECT["Wrapped: normalize output then collect"]
        WRAP_BIND["Wrapped: accept equivalent enums"]
    end
    
    subgraph "Core Utilities"
        NORMALIZE_DP["_normalize_dataproto_like()<br/>Duck typing for DataProto"]
        ENUM_MATCH["Enum.name matching<br/>for Dispatch/Execute"]
    end
    
    ORIG_PAD -->|"replaced by"| WRAP_PAD
    ORIG_SPLIT -->|"replaced by"| WRAP_SPLIT
    ORIG_DISPATCH -->|"replaced by"| WRAP_DISPATCH
    ORIG_COLLECT -->|"replaced by"| WRAP_COLLECT
    ORIG_BIND -->|"replaced by"| WRAP_BIND
    
    WRAP_PAD --> NORMALIZE_DP
    WRAP_SPLIT --> NORMALIZE_DP
    WRAP_COLLECT --> NORMALIZE_DP
    WRAP_BIND --> ENUM_MATCH
```

**Sources:** [alphaapollo/core/__init__.py:73-172](), [alphaapollo/core/__init__.py:194-253]()

Each patched function wraps the original implementation, adding normalization or compatibility logic before delegating to the original. The `_alphaapollo_patched` attribute prevents double-patching.

## Integration with Workflows

The core architecture provides transparent infrastructure that workflows depend on without explicit interaction. When any workflow imports from the core or verl subsystems, the aliasing and patching are already in place.

### Workflow Integration Pattern

```mermaid
graph LR
    subgraph "Workflow Entry Points"
        TEST["alphaapollo.test()"]
        SFT["alphaapollo.sft()"]
        RL["alphaapollo.rl()"]
        EVO["alphaapollo.evo()"]
    end
    
    subgraph "Core Initialization<br/>(Automatic)"
        INIT["ensure_verl_alias()<br/>executed on first import"]
    end
    
    subgraph "Available After Init"
        VERL_IMPORT["import verl<br/>import alphaapollo.core.verl<br/>(both work)"]
        MTR_IMPORT["import alphaapollo.core.multi_turn_rollout<br/>(aliased)"]
        COMPAT["Type compatibility<br/>across import paths"]
    end
    
    TEST --> INIT
    SFT --> INIT
    RL --> INIT
    EVO --> INIT
    
    INIT --> VERL_IMPORT
    INIT --> MTR_IMPORT
    INIT --> COMPAT
    
    VERL_IMPORT -.->|"used by"| TEST
    VERL_IMPORT -.->|"used by"| SFT
    VERL_IMPORT -.->|"used by"| RL
    VERL_IMPORT -.->|"used by"| EVO
```

**Sources:** [alphaapollo/__init__.py:1-5](), [alphaapollo/core/__init__.py:271-273]()

The initialization happens automatically when `pkg_resources` is available [alphaapollo/core/__init__.py:271-273](), ensuring that workflows can import from `verl` or use multi_turn_rollout without explicit setup code.

## Design Patterns

The core architecture employs several key design patterns:

### 1. Lazy Initialization with Automatic Trigger

The `ensure_verl_alias()` function executes automatically when the module is imported, but only if `pkg_resources` is available [alphaapollo/core/__init__.py:271-273](). This provides initialization when needed without forcing it during package distribution or documentation builds.

### 2. Idempotent Patching

Each patching function checks for a `_alphaapollo_patched` attribute before applying patches:
- [alphaapollo/core/__init__.py:80](): `pad_dataproto_to_divisor` check
- [alphaapollo/core/__init__.py:103](): `_split_args_kwargs_data_proto` check
- [alphaapollo/core/__init__.py:185](): `WorkerGroup._bind_worker_method` check

This ensures patches can be safely applied multiple times without accumulating wrapper layers.

### 3. Duck Typing for Compatibility

The `_normalize_dataproto_like()` function [alphaapollo/core/__init__.py:73-78]() uses structural typing (checking for `batch`, `non_tensor_batch`, `meta_info` attributes) rather than strict `isinstance()` checks. This provides compatibility even when type identity differs due to import path variations.

### 4. Registry Patching

After patching dispatch and collect functions, the code updates `DISPATCH_MODE_FN_REGISTRY` entries [alphaapollo/core/__init__.py:143-146](), [alphaapollo/core/__init__.py:169-172]() to ensure that any code using the registry gets the patched versions.

### 5. Capability-Based Validation

Rather than checking class identity with `isinstance()`, patched dispatch functions use capability checks like `hasattr(worker_group, 'world_size')` [alphaapollo/core/__init__.py:131](), [alphaapollo/core/__init__.py:161](). This provides resilience against class identity mismatches in distributed environments.

## Module Structure Summary

The core package structure creates a clean separation between public APIs, initialization logic, and implementation details:

```
alphaapollo/
├── __init__.py                          # Public API: test, sft, rl, evo
├── core/
│   ├── __init__.py                      # Initialization & aliasing
│   └── generation/
│       ├── verl/                        # verl subsystem (aliased to 'verl')
│       └── multi_turn_rollout/          # RL infrastructure (aliased)
├── workflows/                           # Workflow implementations
└── environments/                        # Environment implementations
```

**Sources:** [alphaapollo/__init__.py:1-5](), [alphaapollo/core/__init__.py:1-273]()

This architecture enables AlphaApollo to integrate complex external systems (verl, multi_turn_rollout) while presenting a clean, unified interface to workflow implementations and end users. The automatic initialization and compatibility patching happen transparently, allowing workflows to focus on their core logic rather than import path management.

---