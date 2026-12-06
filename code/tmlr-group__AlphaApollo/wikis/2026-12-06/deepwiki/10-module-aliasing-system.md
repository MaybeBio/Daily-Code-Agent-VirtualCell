# Module Aliasing System

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [alphaapollo/core/__init__.py](alphaapollo/core/__init__.py)

</details>



## Purpose and Scope

The Module Aliasing System enables the AlphaApollo codebase to expose the same Python module through multiple import paths while maintaining object identity. This system ensures that code works correctly whether it imports `verl`, `alphaapollo.core.verl`, or `alphaapollo.core.generation.verl` — all three paths resolve to the same module object in `sys.modules`.

This page documents the alias creation mechanism and module identity management. For information about type compatibility patches and DataProto normalization that work alongside the aliasing system, see [Compatibility and Patching Layer](#4.2).

Sources: [alphaapollo/core/__init__.py:1-273]()

## The Module Aliasing Problem

Python's module system normally creates separate module objects when the same code is imported via different paths. This causes problems when:

1. Code expects `isinstance()` checks to work across import boundaries
2. Module-level state or singletons need to be shared
3. Enum or class identity comparisons fail despite logical equivalence
4. Type guards reject objects from "different" modules that are functionally identical

AlphaApollo solves this by explicitly controlling `sys.modules` entries to ensure multiple import paths reference the same underlying module object.

Sources: [alphaapollo/core/__init__.py:10-61]()

## Module Alias Architecture

```mermaid
graph TB
    subgraph "Import Statements"
        IMP1["import verl"]
        IMP2["import alphaapollo.core.verl"]
        IMP3["import alphaapollo.core.generation.verl"]
        IMP4["from verl.protocol import DataProto"]
    end
    
    subgraph "sys.modules Dictionary"
        KEY1["sys.modules['verl']"]
        KEY2["sys.modules['alphaapollo.core.verl']"]
        KEY3["sys.modules['alphaapollo.core.generation.verl']"]
        KEY4["sys.modules['verl.protocol']"]
        KEY5["sys.modules['alphaapollo.core.verl.protocol']"]
        KEY6["sys.modules['alphaapollo.core.generation.verl.protocol']"]
    end
    
    subgraph "Physical Module Location"
        REAL["alphaapollo/core/generation/verl/__init__.py"]
        PROTO_REAL["alphaapollo/core/generation/verl/protocol/__init__.py"]
    end
    
    subgraph "Module Objects"
        OBJ["Single Module Object<br/>id(verl_module)"]
        PROTO_OBJ["Single Protocol Module<br/>id(protocol_module)"]
    end
    
    IMP1 --> KEY1
    IMP2 --> KEY2
    IMP3 --> KEY3
    IMP4 --> KEY4
    
    KEY1 --> OBJ
    KEY2 --> OBJ
    KEY3 --> OBJ
    
    KEY4 --> PROTO_OBJ
    KEY5 --> PROTO_OBJ
    KEY6 --> PROTO_OBJ
    
    OBJ -.->|loaded from| REAL
    PROTO_OBJ -.->|loaded from| PROTO_REAL
```

**Diagram: Module Identity Mapping** - Multiple import paths in `sys.modules` all reference the same module object, ensuring identity consistency across the codebase.

Sources: [alphaapollo/core/__init__.py:14-31](), [alphaapollo/core/__init__.py:48-57]()

## Initialization and Entry Point

The aliasing system initializes automatically when the `alphaapollo.core` package is imported, controlled by the `ensure_verl_alias()` function.

```mermaid
sequenceDiagram
    participant Import as "import alphaapollo.core"
    participant Init as "alphaapollo/core/__init__.py"
    participant SysMod as "sys.modules"
    participant ImportLib as "importlib.import_module"
    
    Import->>Init: Execute module
    Init->>Init: Check find_spec('pkg_resources')
    
    alt pkg_resources available
        Init->>Init: ensure_verl_alias()
        Init->>SysMod: Create placeholder 'verl'
        Init->>SysMod: Create placeholder 'alphaapollo.core.verl'
        Init->>ImportLib: import 'alphaapollo.core.generation.verl'
        ImportLib-->>Init: real_pkg module object
        Init->>SysMod: sys.modules['verl'] = real_pkg
        Init->>SysMod: sys.modules['alphaapollo.core.verl'] = real_pkg
        Init->>Init: Inject utils submodules
        Init->>Init: _ensure_multi_turn_rollout_alias()
        Init->>Init: Setup protocol consistency
        Init->>Init: _patch_verl_type_guards()
    end
```

**Diagram: Initialization Sequence** - The aliasing system activates during `alphaapollo.core` import when `pkg_resources` is available.

Sources: [alphaapollo/core/__init__.py:271-272](), [alphaapollo/core/__init__.py:10-61]()

## Alias Mappings

The system creates and maintains several alias groups:

### verl Package Aliases

| Import Path | sys.modules Key | Target |
|------------|----------------|---------|
| `import verl` | `verl` | `alphaapollo.core.generation.verl` |
| `import alphaapollo.core.verl` | `alphaapollo.core.verl` | `alphaapollo.core.generation.verl` |
| `from alphaapollo.core.generation import verl` | `alphaapollo.core.generation.verl` | (actual package location) |

### protocol Submodule Consistency

The `verl.protocol` module requires special handling because it may be imported first from any of three paths in long-lived processes like Ray workers:

| Import Path | sys.modules Key | Behavior |
|------------|----------------|----------|
| `import verl.protocol` | `verl.protocol` | Use first-loaded or create new |
| `import alphaapollo.core.verl.protocol` | `alphaapollo.core.verl.protocol` | Reference same object |
| `import alphaapollo.core.generation.verl.protocol` | `alphaapollo.core.generation.verl.protocol` | Reference same object |

The implementation checks which path was loaded first and reuses that module object for all paths:

```
protocol = (
    sys.modules.get("verl.protocol")
    or sys.modules.get("alphaapollo.core.verl.protocol")
    or sys.modules.get("alphaapollo.core.generation.verl.protocol")
)
```

Sources: [alphaapollo/core/__init__.py:14-31](), [alphaapollo/core/__init__.py:48-57]()

### multi_turn_rollout Package Aliases

| Import Path | sys.modules Key | Target |
|------------|----------------|---------|
| `import alphaapollo.core.multi_turn_rollout` | `alphaapollo.core.multi_turn_rollout` | `alphaapollo.core.generation.multi_turn_rollout` |
| `from alphaapollo.core.generation import multi_turn_rollout` | `alphaapollo.core.generation.multi_turn_rollout` | (actual package location) |

This legacy alias supports code that uses the older import path `alphaapollo.core.multi_turn_rollout.*`.

Sources: [alphaapollo/core/__init__.py:256-269]()

## Implementation Details

### Placeholder Creation Phase

The system first creates placeholder modules to prevent import errors during nested package initialization:

```python
# Create placeholder before importing nested package
placeholder = types.ModuleType("verl")
placeholder.__path__ = [str(verl_pkg_dir)]
sys.modules["verl"] = placeholder
```

This placeholder has a `__path__` attribute pointing to the physical directory, allowing absolute imports like `import verl.utils` to resolve correctly during the import of `alphaapollo.core.generation.verl`.

Sources: [alphaapollo/core/__init__.py:14-25]()

### Module Import and Overwrite Phase

After creating placeholders, the system imports the actual package and overwrites the placeholder entries:

```python
# Import real package
real_name = "alphaapollo.core.generation.verl"
real_pkg = import_module(real_name)

# Overwrite all aliases with the real module
sys.modules["verl"] = real_pkg
sys.modules["alphaapollo.core.verl"] = real_pkg
```

This ensures all import paths resolve to the same module object with full functionality.

Sources: [alphaapollo/core/__init__.py:27-31]()

### Submodule Injection

Some submodules are explicitly injected to ensure availability before dependent code runs:

```python
utils = verl.utils
utils.hdfs_io = import_module("alphaapollo.core.generation.verl.utils.hdfs_io")
utils.torch_functional = import_module("alphaapollo.core.generation.verl.utils.torch_functional")
```

This prevents import errors when `multi_turn_rollout` code tries to import `verl.utils.torch_functional` before the module has been naturally imported.

Sources: [alphaapollo/core/__init__.py:34-40]()

### Protocol Module Consistency Logic

The protocol module handling implements a first-wins strategy for long-lived processes:

```mermaid
flowchart TD
    START["Check sys.modules for protocol"]
    CHECK1{"verl.protocol<br/>exists?"}
    CHECK2{"alphaapollo.core.verl.protocol<br/>exists?"}
    CHECK3{"alphaapollo.core.generation.verl.protocol<br/>exists?"}
    IMPORT["Import alphaapollo.core.generation.verl.protocol"]
    BIND["Bind all three paths to protocol object"]
    
    START --> CHECK1
    CHECK1 -->|Yes| BIND
    CHECK1 -->|No| CHECK2
    CHECK2 -->|Yes| BIND
    CHECK2 -->|No| CHECK3
    CHECK3 -->|Yes| BIND
    CHECK3 -->|No| IMPORT
    IMPORT --> BIND
```

**Diagram: Protocol Module Resolution** - The system reuses whichever protocol module path was imported first in the process lifetime.

Sources: [alphaapollo/core/__init__.py:48-57]()

## Module Directory Resolution

The system determines physical package locations using `pathlib`:

```python
verl_pkg_dir = Path(__file__).resolve().parent / "generation" / "verl"
```

This resolves to `alphaapollo/core/generation/verl/` regardless of how the parent module was imported, ensuring consistent `__path__` attributes for placeholder modules.

Sources: [alphaapollo/core/__init__.py:13](), [alphaapollo/core/__init__.py:258]()

## Conditional Initialization

The entire aliasing system only activates when `pkg_resources` is available:

```python
if find_spec("pkg_resources") is not None:
    ensure_verl_alias()
```

This prevents initialization in minimal environments where the aliasing behavior is not needed.

Sources: [alphaapollo/core/__init__.py:271-272]()

## Usage Patterns

### Importing verl from Different Paths

All of these imports resolve to the same module object:

```python
import verl
from verl.protocol import DataProto

# OR

import alphaapollo.core.verl as verl
from alphaapollo.core.verl.protocol import DataProto

# OR

from alphaapollo.core.generation import verl
from alphaapollo.core.generation.verl.protocol import DataProto
```

Object identity checks succeed across all import styles:

```python
assert verl is sys.modules["verl"]
assert verl is sys.modules["alphaapollo.core.verl"]
assert verl is sys.modules["alphaapollo.core.generation.verl"]
```

### Supporting Legacy Import Paths

Code using legacy import paths continues to work:

```python
# Legacy path (still supported)
from alphaapollo.core.multi_turn_rollout.rollout_loop import rollout

# Modern path (equivalent)
from alphaapollo.core.generation.multi_turn_rollout.rollout_loop import rollout
```

Both resolve to the same module and function objects.

Sources: [alphaapollo/core/__init__.py:256-269]()

## Module Alias Summary Table

| Module | Canonical Path | Aliases |
|--------|---------------|---------|
| verl | `alphaapollo.core.generation.verl` | `verl`<br/>`alphaapollo.core.verl` |
| verl.protocol | `alphaapollo.core.generation.verl.protocol` | `verl.protocol`<br/>`alphaapollo.core.verl.protocol` |
| verl.single_controller.base.decorator | `alphaapollo.core.generation.verl.single_controller.base.decorator` | `verl.single_controller.base.decorator`<br/>`alphaapollo.core.verl.single_controller.base.decorator` |
| verl.single_controller.base.worker_group | `alphaapollo.core.generation.verl.single_controller.base.worker_group` | `verl.single_controller.base.worker_group`<br/>`alphaapollo.core.verl.single_controller.base.worker_group` |
| multi_turn_rollout | `alphaapollo.core.generation.multi_turn_rollout` | `alphaapollo.core.multi_turn_rollout` |

Sources: [alphaapollo/core/__init__.py:10-273]()

---