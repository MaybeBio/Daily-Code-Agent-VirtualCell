# License and Legal

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [LICENSE](LICENSE)

</details>



This document covers the licensing terms and legal conditions that govern the use, modification, and distribution of the single-cell perturbation benchmarking repository. It explains the Apache License Version 2.0 terms and their practical implications for researchers, developers, and organizations using this codebase.

For information about the development environment setup, see [Development Environment](#5).

## License Overview

The repository is distributed under the Apache License Version 2.0, as specified in [LICENSE:1-202](). This is a permissive open-source license that allows broad usage while requiring attribution and license preservation.

### Key License Characteristics

| Aspect | Details |
|--------|---------|
| License Type | Apache License 2.0 |
| License Date | January 2004 |
| Permissions | Commercial use, modification, distribution, patent use |
| Conditions | License inclusion, state changes, copyright notice |
| Limitations | Liability, warranty |

## License Permissions

The Apache 2.0 license grants comprehensive rights to users of the repository:

### Copyright License Grant

The license provides a perpetual, worldwide, non-exclusive, royalty-free copyright license as defined in [LICENSE:66-72](). Users may:

- Reproduce the work
- Prepare derivative works
- Publicly display and perform
- Sublicense and distribute
- Use in both source and object form

### Patent License Grant

Patent protection is provided through [LICENSE:73-87](), granting users rights to patent claims that are necessarily infringed by contributions to the work.

```mermaid
graph TB
    subgraph "Repository Components"
        LICENSE_FILE["LICENSE file"]
        FASTPERT["FastPert Platform<br/>check_degs.py<br/>check_pathways.py"]
        DATA_FILES["Data Files<br/>*.csv datasets"]
        DEV_CONFIG["Development Config<br/>devcontainer.json"]
        DOCS["Documentation<br/>README.md files"]
    end
    
    subgraph "License Coverage"
        APACHE_2["Apache 2.0 License<br/>Lines 1-202"]
        COPYRIGHT["Copyright Grant<br/>Lines 66-72"]
        PATENT["Patent Grant<br/>Lines 73-87"]
        CONDITIONS["License Conditions<br/>Lines 89-129"]
    end
    
    LICENSE_FILE --> APACHE_2
    APACHE_2 --> COPYRIGHT
    APACHE_2 --> PATENT
    APACHE_2 --> CONDITIONS
    
    FASTPERT --> COPYRIGHT
    DATA_FILES --> COPYRIGHT
    DEV_CONFIG --> COPYRIGHT
    DOCS --> COPYRIGHT
```

Sources: [LICENSE:1-202]()

## Conditions and Obligations

Users must comply with specific conditions when redistributing or modifying the work:

### Redistribution Requirements

As specified in [LICENSE:89-129](), redistributions must:

1. **Include License Copy**: Provide recipients with a copy of the Apache 2.0 license [LICENSE:94-95]()
2. **State Changes**: Mark modified files with prominent change notices [LICENSE:97-98]()
3. **Preserve Notices**: Retain copyright, patent, trademark, and attribution notices [LICENSE:100-103]()
4. **NOTICE File**: Include NOTICE file contents if present [LICENSE:106-121]()

### Modification Guidelines

When creating derivative works:

- Original attribution notices must be preserved
- Additional copyright statements may be added [LICENSE:123-124]()
- Different license terms may apply to modifications only [LICENSE:124-128]()
- Overall distribution must comply with Apache 2.0 terms

```mermaid
flowchart TD
    USER["Repository User"]
    
    subgraph "Use Cases"
        RESEARCH["Research Use<br/>Academic studies"]
        COMMERCIAL["Commercial Use<br/>Industry applications"]
        MODIFICATION["Code Modification<br/>Custom implementations"]
        REDISTRIBUTION["Redistribution<br/>Sharing derivatives"]
    end
    
    subgraph "License Obligations"
        INCLUDE_LICENSE["Include LICENSE file<br/>Lines 94-95"]
        MARK_CHANGES["Mark file changes<br/>Lines 97-98"]
        PRESERVE_NOTICES["Preserve attributions<br/>Lines 100-103"]
        NO_WARRANTY["Accept no warranty<br/>Lines 143-151"]
    end
    
    USER --> RESEARCH
    USER --> COMMERCIAL
    USER --> MODIFICATION
    USER --> REDISTRIBUTION
    
    RESEARCH --> NO_WARRANTY
    COMMERCIAL --> INCLUDE_LICENSE
    MODIFICATION --> MARK_CHANGES
    REDISTRIBUTION --> PRESERVE_NOTICES
    REDISTRIBUTION --> INCLUDE_LICENSE
```

Sources: [LICENSE:89-129]()

## Contributions and Submissions

### Contribution Licensing

All contributions submitted to the repository are governed by [LICENSE:130-136]():

- Contributions are licensed under the same Apache 2.0 terms
- No additional terms or conditions apply unless explicitly stated
- Separate license agreements may override these defaults

### Contributor Definitions

The license defines contributors in [LICENSE:62-64]() as both the licensor and any individual or legal entity whose contributions are incorporated into the work.

## Limitations and Disclaimers

### Warranty Disclaimer

The repository is provided "AS IS" without warranties as stated in [LICENSE:143-151](). The disclaimer covers:

- **Express or implied warranties**
- **Merchantability conditions**
- **Fitness for particular purpose**
- **Non-infringement guarantees**

### Liability Limitations

Contributors are protected from liability under [LICENSE:153-163]() for:

- Direct and indirect damages
- Special, incidental, or consequential damages
- Commercial damages or losses
- Computer failure or malfunction

### Trademark Restrictions

The license does not grant trademark rights as specified in [LICENSE:138-141](). Users cannot use trade names, trademarks, or service marks except for attribution purposes.

## Practical Implications

### For Researchers and Academics

| Action | Requirement | Reference |
|--------|-------------|-----------|
| Using FastPert tools | Accept no warranty | [LICENSE:143-151]() |
| Publishing research | Include attribution | [LICENSE:100-103]() |
| Sharing modified code | Mark changes, include license | [LICENSE:97-98](), [LICENSE:94-95]() |

### For Commercial Users

Commercial use is explicitly permitted, but requires:

- License file inclusion in distributions
- Preservation of copyright notices
- Clear marking of any modifications
- Acceptance of liability limitations

### For Contributors

When contributing to the repository:

- Contributions automatically fall under Apache 2.0 terms [LICENSE:130-136]()
- Contributors grant the same patent rights [LICENSE:73-87]()
- Additional liability protection may be offered [LICENSE:165-174]()

Sources: [LICENSE:1-202]()