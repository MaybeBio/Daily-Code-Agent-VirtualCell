# Development Environment

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.devcontainer/devcontainer.json](.devcontainer/devcontainer.json)

</details>



This document covers the containerized development environment setup for the single-cell perturbation benchmarking repository. The development environment provides a standardized, reproducible setup using Docker containers with VS Code integration to run the FastPert interactive platform.

For information about the FastPert applications themselves, see [FastPert Interactive Platform](#2). For details about the data resources used by the platform, see [Data Resources](#3).

## Container Configuration

The development environment is configured through a VS Code devcontainer specification that provisions a Python 3.11 environment with all necessary dependencies pre-installed.

### Base Container Image

The environment uses Microsoft's official Python devcontainer image as its foundation:

| Configuration | Value |
|---------------|-------|
| Base Image | `mcr.microsoft.com/devcontainers/python:1-3.11-bullseye` |
| Python Version | 3.11 |
| Operating System | Debian Bullseye |
| Container Name | "Python 3" |

The container specification automatically handles the installation of system packages via `packages.txt` and Python dependencies via `requirements.txt` if these files are present in the repository.

**Container Architecture**
```mermaid
graph TB
    subgraph "devcontainer_json"["devcontainer.json"]
        image["mcr.microsoft.com/devcontainers/python:1-3.11-bullseye"]
        name["Python 3"]
        updateContentCommand["updateContentCommand"]
        postAttachCommand["postAttachCommand"]
    end
    
    subgraph "Runtime_Environment"["Runtime Environment"]
        python311["Python 3.11"]
        streamlit["Streamlit Server"]
        port8501["Port 8501"]
    end
    
    subgraph "Application_Layer"["Application Layer"]
        check_degs["FastPert/check_degs.py"]
        README["README.md"]
    end
    
    image --> python311
    updateContentCommand --> streamlit
    postAttachCommand --> streamlit
    streamlit --> port8501
    streamlit --> check_degs
    name --> check_degs
    name --> README
```

Sources: [.devcontainer/devcontainer.json:1-33]()

## VS Code Integration

The devcontainer provides deep integration with Visual Studio Code through customized settings and extensions.

### Extensions and Settings

The environment automatically installs essential Python development extensions:

| Extension | Purpose |
|-----------|---------|
| `ms-python.python` | Core Python language support |
| `ms-python.vscode-pylance` | Advanced Python language server |

### Automatic File Opening

When the container starts, it automatically opens key files to provide immediate context:

- `README.md` - Repository documentation and overview
- `FastPert/check_degs.py` - Primary DEG query application

**VS Code Integration Flow**
```mermaid
graph LR
    subgraph "vscode_customizations"["VS Code Customizations"]
        settings["settings: {}"]
        extensions["extensions[]"]
        ms_python["ms-python.python"]
        ms_pylance["ms-python.vscode-pylance"]
    end
    
    subgraph "codespaces_customizations"["Codespaces Customizations"]
        openFiles["openFiles[]"]
        readme_open["README.md"]
        check_degs_open["FastPert/check_degs.py"]
    end
    
    extensions --> ms_python
    extensions --> ms_pylance
    openFiles --> readme_open
    openFiles --> check_degs_open
    
    ms_python --> check_degs_open
    ms_pylance --> check_degs_open
```

Sources: [.devcontainer/devcontainer.json:5-18]()

## Automatic Setup Process

The development environment executes a two-phase setup process to ensure all dependencies are properly installed and the application is ready to use.

### Update Content Command

The `updateContentCommand` handles system-level package installation and Python dependency management:

```bash
[ -f packages.txt ] && sudo apt update && sudo apt upgrade -y && sudo xargs apt install -y <packages.txt; 
[ -f requirements.txt ] && pip3 install --user -r requirements.txt; 
pip3 install --user streamlit; 
echo '✅ Packages installed and Requirements met'
```

This command:
1. Checks for `packages.txt` and installs system packages if present
2. Checks for `requirements.txt` and installs Python packages if present  
3. Explicitly installs Streamlit for the web interface
4. Provides confirmation feedback

### Post Attach Command

The `postAttachCommand` automatically starts the Streamlit server after container setup:

```bash
streamlit run FastPert/check_degs.py --server.enableCORS false --server.enableXsrfProtection false
```

This starts the DEG query application with CORS and XSRF protection disabled for development convenience.

Sources: [.devcontainer/devcontainer.json:20-23]()

## Port Configuration and Service Access

The development environment configures automatic port forwarding to provide seamless access to the running Streamlit application.

### Port Forwarding Setup

| Configuration | Value |
|---------------|-------|
| Forward Port | 8501 |
| Port Label | "Application" |
| Auto Forward Behavior | `openPreview` |

The container automatically forwards port 8501 (Streamlit's default port) and opens a preview when the service becomes available.

**Service Startup and Port Flow**
```mermaid
graph TD
    subgraph "Container_Startup"["Container Startup"]
        updateContentCommand_exec["updateContentCommand execution"]
        postAttachCommand_exec["postAttachCommand execution"]
    end
    
    subgraph "Service_Layer"["Service Layer"]
        streamlit_server["streamlit run FastPert/check_degs.py"]
        port_8501["Port 8501"]
        cors_disabled["--server.enableCORS false"]
        xsrf_disabled["--server.enableXsrfProtection false"]
    end
    
    subgraph "Access_Layer"["Access Layer"]
        forwardPorts["forwardPorts: [8501]"]
        portsAttributes["portsAttributes"]
        openPreview["onAutoForward: openPreview"]
        application_label["label: Application"]
    end
    
    updateContentCommand_exec --> postAttachCommand_exec
    postAttachCommand_exec --> streamlit_server
    streamlit_server --> port_8501
    streamlit_server --> cors_disabled
    streamlit_server --> xsrf_disabled
    
    port_8501 --> forwardPorts
    forwardPorts --> portsAttributes
    portsAttributes --> openPreview
    portsAttributes --> application_label
```

Sources: [.devcontainer/devcontainer.json:21-32]()

## Development Workflow

The containerized environment provides a complete development workflow from setup to application access:

1. **Container Initialization**: VS Code starts the devcontainer using the specified Python 3.11 base image
2. **Dependency Installation**: System packages and Python requirements are automatically installed
3. **Extension Setup**: Python development extensions are loaded and configured
4. **File Access**: Key repository files are automatically opened for immediate access
5. **Service Startup**: Streamlit server launches and serves the DEG query application
6. **Port Forwarding**: Application becomes accessible through forwarded port 8501
7. **Preview Launch**: Browser preview automatically opens to the running application

This workflow ensures that developers can immediately begin using and modifying the FastPert platform without manual configuration steps.

Sources: [.devcontainer/devcontainer.json:1-33]()

---