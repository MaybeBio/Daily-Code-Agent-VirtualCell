# License

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [LICENSE](LICENSE)

</details>



This page provides comprehensive information about the licensing terms and legal requirements for the UniCure system. It covers the Apache License 2.0 terms, copyright information, permitted uses, and obligations for users and contributors.

For information about system setup and installation requirements, see [Getting Started](#2). For technical documentation about the codebase structure, see [System Architecture](#3).

## License Overview

The UniCure system is distributed under the Apache License Version 2.0, a permissive open-source license that allows broad usage while maintaining certain protections for contributors.

### License Structure

```mermaid
graph TB
    Apache["Apache License 2.0<br/>January 2004"]
    
    subgraph "Core Permissions"
        Use["Commercial Use"]
        Modify["Modification"]
        Distribute["Distribution"]
        Patent["Patent Grant"]
        Private["Private Use"]
    end
    
    subgraph "Key Obligations"
        Notice["Include License"]
        Changes["State Changes"]
        Copyright["Preserve Copyright"]
        Attribution["Include Attribution"]
    end
    
    subgraph "Protections"
        Warranty["No Warranty"]
        Liability["Limited Liability"]
        Trademark["No Trademark Grant"]
    end
    
    Apache --> Core Permissions
    Apache --> Key Obligations
    Apache --> Protections
```

**Sources:** [LICENSE:1-3]()

### Copyright Information

The UniCure system is copyrighted by the original authors and contributors:

| **Copyright Holder** | **Year** | **Details** |
|---------------------|----------|-------------|
| exi Chen, Saisai Tian, Luonan Chen et al. | 2025 | Original authors and contributors |

**Sources:** [LICENSE:189]()

## Permissions Granted

The Apache License 2.0 grants users the following permissions:

### Usage Rights

```mermaid
flowchart LR
    subgraph "Source Code"
        SourceUse["Use UniCure<br/>Source Code"]
        SourceModify["Modify<br/>Components"]
        SourceDistribute["Distribute<br/>Modifications"]
    end
    
    subgraph "Commercial Applications"
        CommercialUse["Commercial<br/>Usage"]
        SellProducts["Sell Products<br/>Using UniCure"]
        ServiceProvider["Provide Services<br/>Based on UniCure"]
    end
    
    subgraph "Derivative Works"
        CreateDerivatives["Create Derivative<br/>Works"]
        CombineCode["Combine with<br/>Other Software"]
        IntegrateProducts["Integrate into<br/>Products"]
    end
    
    SourceUse --> CommercialUse
    SourceModify --> CreateDerivatives
    SourceDistribute --> IntegrateProducts
    
    CommercialUse --> SellProducts
    CommercialUse --> ServiceProvider
    CreateDerivatives --> CombineCode
```

**Sources:** [LICENSE:66-72](), [LICENSE:73-87]()

### Patent Rights

The license includes an express patent grant covering any patent claims necessarily infringed by the software. However, patent litigation against the project will terminate patent rights for the litigating party.

**Sources:** [LICENSE:73-87]()

## Obligations and Requirements

Users of the UniCure system must comply with specific obligations:

### Distribution Requirements

When redistributing the UniCure system or derivative works, you must:

| **Requirement** | **Description** | **Location** |
|----------------|-----------------|--------------|
| **Include License** | Provide copy of Apache License 2.0 | [LICENSE:94-95]() |
| **State Changes** | Mark modified files with change notices | [LICENSE:97-98]() |
| **Preserve Notices** | Retain copyright, patent, trademark notices | [LICENSE:100-104]() |
| **Include NOTICE** | Include NOTICE file if present in distribution | [LICENSE:106-121]() |

### Attribution Requirements

```mermaid
graph TD
    Redistribution["Redistributing UniCure<br/>or Derivative Works"]
    
    subgraph "Required Inclusions"
        LicenseCopy["Copy of Apache License 2.0"]
        ChangeNotices["Notices of File Changes"]
        OriginalNotices["Original Copyright Notices"]
        NoticeFile["NOTICE File (if present)"]
    end
    
    subgraph "Placement Options"
        WithSource["With Source Code"]
        WithDocumentation["In Documentation"]
        InDisplay["In Application Display"]
        SeparateNotice["Separate NOTICE File"]
    end
    
    Redistribution --> Required Inclusions
    Required Inclusions --> Placement Options
```

**Sources:** [LICENSE:89-121]()

## Warranty and Liability

The Apache License 2.0 includes important disclaimers that affect users of the UniCure system:

### Warranty Disclaimer

The UniCure system is provided "AS IS" without warranties of any kind, including:
- No warranty of merchantability
- No warranty of fitness for particular purpose
- No warranty of non-infringement
- No warranty of title

**Sources:** [LICENSE:143-151]()

### Limitation of Liability

Contributors to the UniCure project have limited liability for damages arising from use of the software, except in cases of deliberate and grossly negligent acts.

**Sources:** [LICENSE:153-163]()

## License Application Framework

For developers working with the UniCure codebase:

```mermaid
flowchart TD
    subgraph "Using UniCure"
        Download["Download UniCure"]
        UseAsIs["Use As-Is<br/>No modifications"]
        ModifyCode["Modify Source Code"]
        CreateDerivative["Create Derivative Work"]
    end
    
    subgraph "Distribution Scenarios"
        InternalUse["Internal Use Only<br/>No distribution"]
        PublicDistribution["Public Distribution"]
        CommercialProduct["Commercial Product"]
    end
    
    subgraph "License Compliance"
        NoCompliance["No License Requirements"]
        BasicCompliance["Include License + Notices"]
        FullCompliance["Full Attribution + Change Notices"]
    end
    
    Download --> UseAsIs
    Download --> ModifyCode
    ModifyCode --> CreateDerivative
    
    UseAsIs --> InternalUse
    UseAsIs --> PublicDistribution
    CreateDerivative --> CommercialProduct
    
    InternalUse --> NoCompliance
    PublicDistribution --> BasicCompliance
    CommercialProduct --> FullCompliance
```

**Sources:** [LICENSE:89-128]()

## Contributing to UniCure

Contributors should understand that contributions are made under the Apache License 2.0 terms:

### Contribution Terms

- Contributions are submitted under Apache License 2.0 terms
- No additional license agreements required unless explicitly stated
- Contributors grant same license rights to their contributions

**Sources:** [LICENSE:130-136]()

### License Boilerplate

The standard Apache License boilerplate for new files in the UniCure project should include:

```
Copyright [2025] [exi Chen, Saisai Tian, Luonan Chen et al.]

Licensed under the Apache License, Version 2.0 (the "License");
you may not use this file except in compliance with the License.
You may obtain a copy of the License at

    http://www.apache.org/licenses/LICENSE-2.0

Unless required by applicable law or agreed to in writing, software
distributed under the License is distributed on an "AS IS" BASIS,
WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
See the License for the specific language governing permissions and
limitations under the License.
```

**Sources:** [LICENSE:178-201]()

## Additional Considerations

### Trademark Rights

The Apache License does not grant permission to use trade names, trademarks, service marks, or product names of the licensor, except for reasonable and customary use in describing the origin of the work.

**Sources:** [LICENSE:138-141]()

### Additional Liability

While redistributing the work, you may choose to offer support, warranty, or other liability obligations, but only on your own behalf and sole responsibility, not on behalf of other contributors.

**Sources:** [LICENSE:165-174]()