# Troubleshooting

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.claude/settings.local.json](.claude/settings.local.json)
- [CASSIA_R/R/annotator.R](CASSIA_R/R/annotator.R)
- [CASSIA_R/inst/python/__pycache__/annotation_boost.cpython-310.pyc](CASSIA_R/inst/python/__pycache__/annotation_boost.cpython-310.pyc)
- [CASSIA_R/inst/python/__pycache__/llm_utils.cpython-310.pyc](CASSIA_R/inst/python/__pycache__/llm_utils.cpython-310.pyc)
- [CASSIA_R/inst/python/__pycache__/main_function_code.cpython-310.pyc](CASSIA_R/inst/python/__pycache__/main_function_code.cpython-310.pyc)
- [CASSIA_R/inst/python/__pycache__/merging_annotation_code.cpython-310.pyc](CASSIA_R/inst/python/__pycache__/merging_annotation_code.cpython-310.pyc)
- [CASSIA_R/inst/python/__pycache__/tools_function.cpython-310.pyc](CASSIA_R/inst/python/__pycache__/tools_function.cpython-310.pyc)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/app/[locale]/page.tsx](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/app/[locale]/page.tsx)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/components/sidebar.tsx](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/components/sidebar.tsx)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/public/images/cassia-icon.png](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/public/images/cassia-icon.png)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/public/images/cassia-icon.svg](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/public/images/cassia-icon.svg)
- [docs/README.md](docs/README.md)
- [docs/README_CN.md](docs/README_CN.md)
- [docs/cassia_javascript/cassia-web/components/ProgressTracker.tsx](docs/cassia_javascript/cassia-web/components/ProgressTracker.tsx)
- [docs/cassia_javascript/cassia-web/lib/stores/api-key-store-simple.ts](docs/cassia_javascript/cassia-web/lib/stores/api-key-store-simple.ts)
- [docs/finallogo.png](docs/finallogo.png)

</details>



This page provides solutions to common problems encountered when installing, configuring, and running CASSIA. The troubleshooting guide is organized by error type and includes platform-specific solutions for Windows, macOS, and Linux systems.

For general installation instructions, see [Installation and Setup](#2). For API key configuration details, see [API Key Management](#9.3). For web application-specific issues, see [Web Application Architecture](#6.1).

---

## Diagnostic System Overview

CASSIA includes a comprehensive diagnostic system that automatically detects and provides platform-specific solutions for common issues. The system performs pre-flight checks during package loading and provides detailed error messages with actionable steps.

```mermaid
graph TD
    Start["Package Load: library(CASSIA)"] --> Check1[".check_python_available()"]
    Check1 -->|Not Found| Error1["python_not_found error"]
    Check1 -->|Found| Check2[".check_python_version()"]
    
    Check2 -->|"< 3.8"| Error2["python_version error"]
    Check2 -->|">= 3.8"| Check3[".check_env_managers_available()"]
    
    Check3 -->|None Available| Error3["no_env_manager error"]
    Check3 -->|Available| Check4[".check_env_exists()"]
    
    Check4 -->|Not Exists| Setup1["setup_cassia_env()"]
    Check4 -->|Exists| Activate["reticulate::use_virtualenv() or use_condaenv()"]
    
    Setup1 -->|Success| Import["import_from_path('CASSIA')"]
    Setup1 -->|Fail| Error4["env_setup_failed error"]
    
    Activate --> Import
    Import -->|Success| Ready["Package Ready"]
    Import -->|Fail| Error5["package_install_failed error"]
    
    Error1 --> Show1[".show_setup_error()"]
    Error2 --> Show1
    Error3 --> Show1
    Error4 --> Show1
    Error5 --> Show1
    
    Show1 --> PlatformMsg["Platform-specific instructions"]
```

**Sources:** [CASSIA_R/R/annotator.R:375-490]()

---

## Installation Issues

### Python Not Found

**Symptom:** Error message stating "Python is not installed or not found in your system PATH."

**Diagnosis:** The system cannot locate a Python installation using `Sys.which()` or `py_discover_config()`.

| Platform | Common Causes | Solution Steps |
|----------|---------------|----------------|
| **Windows** | Python not in PATH, or installed without "Add to PATH" option | 1. Download Python 3.10+ from python.org<br>2. **CHECK** "Add Python to PATH" during install<br>3. Restart R/RStudio completely<br>4. Run `library(CASSIA)` |
| **macOS** | No Python installed, or only system Python 2.x | 1. Install via Homebrew: `brew install python@3.10`<br>2. Or download installer from python.org<br>3. Restart R/RStudio<br>4. Run `library(CASSIA)` |
| **Linux** | Python 3 not installed or `python3-venv` missing | **Ubuntu/Debian:**<br>`sudo apt update && sudo apt install python3 python3-pip python3-venv`<br>**CentOS/RHEL:**<br>`sudo yum install python3 python3-pip` |

**Detection Function:**
```r
# CASSIA_R/R/annotator.R:23-68
.check_python_available()
```

**Error Message Template:** The system uses `.error_messages$python_not_found` to provide platform-specific instructions. The error includes download links and step-by-step installation guides.

**Sources:** [CASSIA_R/R/annotator.R:162-190](), [CASSIA_R/R/annotator.R:531-598]()

---

### Python Version Too Old

**Symptom:** "Your Python version is not compatible with CASSIA" or "Found Python X.X, but CASSIA requires Python 3.8+"

**Diagnosis:** Python version < 3.8 detected by `.check_python_version()`.

```mermaid
graph LR
    Check["Version Check"] --> Parse["Parse major.minor from python --version"]
    Parse --> Compare{"version >= 3.8?"}
    Compare -->|Yes| OK["Continue"]
    Compare -->|No| Error["python_version error"]
    Error --> Platform{"Platform?"}
    Platform -->|Windows| Win["Provide Windows upgrade steps"]
    Platform -->|macOS| Mac["Provide Homebrew or installer steps"]
    Platform -->|Linux| Linux["Provide apt/yum steps or pyenv"]
```

**Solutions by Platform:**

**Windows:**
1. Download Python 3.10 or higher from https://www.python.org/downloads/
2. During installation, check "Add Python to PATH"
3. You may need to uninstall the old version first
4. Restart R/RStudio
5. Verify: `system('python --version')`

**macOS:**
```bash
# Using Homebrew (recommended)
brew install python@3.10
brew link python@3.10

# Verify
python3 --version
```

**Linux (Ubuntu/Debian):**
```bash
sudo apt update
sudo apt install python3.10 python3.10-venv
```

**Sources:** [CASSIA_R/R/annotator.R:71-91](), [CASSIA_R/R/annotator.R:600-662]()

---

### Environment Manager Not Available

**Symptom:** "Cannot create Python environment (no virtualenv or conda found)"

**Diagnosis:** Neither `virtualenv` nor `conda` is available, detected by `.check_env_managers_available()`.

The system attempts to use `virtualenv` first (simpler and more reliable), then falls back to conda if virtualenv fails.

```mermaid
graph TD
    Setup["setup_cassia_env(method='auto')"] --> CheckExist{".check_env_exists()"}
    
    CheckExist -->|Virtualenv Exists| UseVirt[".try_virtualenv_setup()"]
    CheckExist -->|Conda Exists| UseConda[".try_conda_setup()"]
    CheckExist -->|Neither Exists| TryCreate["Try Create New"]
    
    TryCreate --> TryVirt[".try_virtualenv_setup()"]
    TryVirt -->|Success| Done["Environment Ready"]
    TryVirt -->|Fail| TryConda2[".try_conda_setup()"]
    
    TryConda2 -->|Success| Done
    TryConda2 -->|Fail| Error["Both methods failed"]
    
    UseVirt --> Done
    UseConda --> Done
```

**Solutions:**

| Platform | Install virtualenv | Install conda (alternative) |
|----------|-------------------|----------------------------|
| **Windows** | Open Command Prompt:<br>`pip install virtualenv` | Download Miniconda:<br>https://docs.conda.io/en/latest/miniconda.html |
| **macOS** | `pip3 install virtualenv` | Download Miniconda or use Homebrew:<br>`brew install miniconda` |
| **Linux** | `sudo apt install python3-venv`<br>or `pip3 install virtualenv` | Download and install Miniconda |

**Manual Environment Creation (if automatic setup fails):**

```bash
# Windows (Command Prompt)
python -m venv %USERPROFILE%\.virtualenvs\cassia_env

# macOS/Linux
python3 -m venv ~/.virtualenvs/cassia_env

# Or using conda
conda create -n cassia_env python=3.10
```

**Sources:** [CASSIA_R/R/annotator.R:143-159](), [CASSIA_R/R/annotator.R:664-726](), [CASSIA_R/R/annotator.R:899-957]()

---

### Environment Setup Failed

**Symptom:** "Failed to create the CASSIA Python environment" with details about permission issues or network problems.

**Common Causes:**
1. Insufficient permissions to create directories
2. Network connectivity issues (packages cannot download)
3. Firewall/proxy blocking PyPI access
4. Disk space insufficient

**Solutions:**

**Windows - Permission Issues:**
```r
# Run R/RStudio as Administrator (one time only)
# Right-click R/RStudio -> "Run as administrator"
library(CASSIA)
setup_cassia_env()
```

**Corporate Firewall/Proxy:**
```r
# Configure proxy before setup
Sys.setenv(http_proxy = 'http://your-proxy:port')
Sys.setenv(https_proxy = 'http://your-proxy:port')
library(CASSIA)
setup_cassia_env()
```

**Network Issues - Manual Package Installation:**
```bash
# Windows Command Prompt
pip install openai pandas numpy anthropic requests matplotlib seaborn mygene

# macOS/Linux Terminal
pip3 install openai pandas numpy anthropic requests matplotlib seaborn mygene
```

After manual installation, restart R and run `library(CASSIA)`.

**Sources:** [CASSIA_R/R/annotator.R:247-285](), [CASSIA_R/R/annotator.R:728-779](), [CASSIA_R/R/annotator.R:990-1057]()

---

## API Key and Authentication Issues

### API Key Not Set

**Symptom:** "OPENAI_API_KEY environment variable is not set" or authentication errors when calling functions.

**Diagnosis:** The API key is not configured in the environment or was set incorrectly.

```mermaid
graph TD
    Call["runCASSIA_batch() or similar"] --> Check{".require_python()"}
    Check -->|Fail| PyError["Python setup error"]
    Check -->|Pass| RunAnalysis["_run_core_analysis()"]
    
    RunAnalysis --> GetKey["os.environ.get('XXX_API_KEY')"]
    GetKey -->|None| AuthError["CUSTOMIZED_API_KEY not set error"]
    GetKey -->|Exists| CallLLM["call_llm()"]
    
    CallLLM --> APICall["HTTP Request to Provider"]
    APICall -->|401| RetryLogic["Retry with exponential backoff"]
    APICall -->|200| Success["Return results"]
    
    RetryLogic -->|Max retries| FinalError["Authentication failed after retries"]
```

**Solution Steps:**

1. **For OpenRouter (Recommended):**
```r
library(CASSIA)
setLLMApiKey("sk-or-v1-...", provider = "openrouter", persist = TRUE)
```

2. **For OpenAI:**
```r
setLLMApiKey("sk-...", provider = "openai", persist = TRUE)
```

3. **For Anthropic:**
```r
setLLMApiKey("sk-ant-...", provider = "anthropic", persist = TRUE)
```

4. **For Custom Providers (e.g., DeepSeek):**
```r
setLLMApiKey("sk-...", provider = "https://api.deepseek.com", persist = TRUE)
```

**Verification:**
```r
# Check if key is set (without revealing the key)
nchar(Sys.getenv("OPENROUTER_API_KEY")) > 0  # Should be TRUE
```

**Sources:** [CASSIA_R/inst/python/tools_function.cpython-310.pyc](), [docs/README.md:74-111]()

---

### API Authentication Failed (401 Error)

**Symptom:** Error messages containing "401", "API key", or "authentication" during analysis.

**Error Handling System:** CASSIA implements automatic retry logic with exponential backoff for transient authentication failures.

```mermaid
stateDiagram-v2
    [*] --> Attempt1: "Initial API call"
    Attempt1 --> Check401: "Response received"
    Check401 --> Success: "200 OK"
    Check401 --> Retry: "401 or API key error"
    
    Retry --> Wait1: "Wait 2s"
    Wait1 --> Attempt2: "Retry attempt 1"
    Attempt2 --> Success: "200 OK"
    Attempt2 --> Wait2: "401 again, wait 4s"
    Wait2 --> Attempt3: "Retry attempt 2"
    Attempt3 --> Success: "200 OK"
    Attempt3 --> FinalFail: "Still failing"
    
    Success --> [*]
    FinalFail --> [*]: "Report authentication failure"
```

**Common Causes and Solutions:**

| Error Pattern | Cause | Solution |
|---------------|-------|----------|
| "Invalid API key" | Wrong key or typo | Verify key from provider dashboard, re-set with `setLLMApiKey()` |
| "API key not active" | Key not yet activated | Wait a few minutes after creating key, then retry |
| "Insufficient credits" | Account has no credits | Add credits to provider account |
| "Rate limit exceeded" | Too many requests | Use `max_workers` parameter to reduce parallel requests |
| "Model not accessible" | Subscription doesn't include model | Choose a different model or upgrade subscription |

**Check Key Validity:**
```r
# Test with a simple call
library(CASSIA)
markers <- loadExampleMarkers(processed = TRUE)
result <- runCASSIA(
  model = "google/gemini-2.5-flash",
  temperature = 0.2,
  marker_list = head(markers$Markers, 20),
  tissue = "lung",
  species = "human",
  provider = "openrouter"
)
```

If this succeeds, your API key is valid. If it fails, check the error message for specific guidance.

**Sources:** [CASSIA_R/R/annotator.R:785-896](), [docs/README.md:102-111]()

---

## Runtime Errors

### Python Module Import Errors

**Symptom:** "ModuleNotFoundError: No module named 'openai'" or similar for other packages.

**Diagnosis:** Required Python packages are not installed in the CASSIA environment.

**Solution:**

1. **Reinstall the environment:**
```r
library(CASSIA)
setup_cassia_env()
```

2. **Manual package installation (if above fails):**
```bash
# Activate the environment first
# Windows:
%USERPROFILE%\.virtualenvs\cassia_env\Scripts\activate.bat

# macOS/Linux:
source ~/.virtualenvs/cassia_env/bin/activate

# Then install packages
pip install openai pandas numpy anthropic requests matplotlib seaborn mygene
```

3. **Verify installation:**
```r
library(reticulate)
py_config()  # Should show cassia_env Python
```

**Required Package List:**
- `openai` - OpenAI API client
- `pandas` - Data manipulation
- `numpy` - Numerical operations
- `anthropic` - Anthropic API client
- `requests` - HTTP requests
- `matplotlib` - Plotting (optional)
- `seaborn` - Advanced plotting (optional)
- `mygene` - Gene ID conversion

**Sources:** [CASSIA_R/R/annotator.R:287-313](), [CASSIA_R/R/annotator.R:1004-1007]()

---

### Reticulate Configuration Issues

**Symptom:** "Python shared library not found" or "Could not find platform independent libraries"

**Diagnosis:** Reticulate cannot properly initialize the Python environment.

**Solutions:**

1. **Check Python configuration:**
```r
library(reticulate)
py_config()
```

Look for any errors in the output. The Python version should be >= 3.8 and point to the cassia_env.

2. **Manually specify Python:**
```r
# Point to specific Python installation
library(reticulate)
use_python("/path/to/python", required = TRUE)
library(CASSIA)
```

3. **Recreate environment:**
```r
# Remove existing environment
# virtualenv:
virtualenv_remove("cassia_env")
# or conda:
conda_remove("cassia_env")

# Recreate
library(CASSIA)
setup_cassia_env()
```

**Sources:** [CASSIA_R/R/annotator.R:421-489]()

---

### Memory Errors During Batch Processing

**Symptom:** "MemoryError" or system freezing during `runCASSIA_batch()` with many clusters.

**Cause:** Too many parallel workers or very large marker lists consuming excessive memory.

**Solutions:**

1. **Reduce parallel workers:**
```r
# Default is 4, try reducing to 2 or 1
runCASSIA_batch(
  marker = markers,
  output_name = "results",
  tissue = "lung",
  species = "human",
  max_workers = 1  # Process sequentially
)
```

2. **Reduce marker list size:**
```r
runCASSIA_batch(
  marker = markers,
  output_name = "results",
  tissue = "lung",
  species = "human",
  n_genes = 20,  # Reduce from default 50
  max_workers = 2
)
```

3. **Process in chunks:**
```r
# Split large dataset into smaller batches
clusters <- unique(markers$cluster)
n_chunks <- 3
chunks <- split(clusters, ceiling(seq_along(clusters) / ceiling(length(clusters) / n_chunks)))

for (i in seq_along(chunks)) {
  subset_markers <- markers[markers$cluster %in% chunks[[i]], ]
  runCASSIA_batch(
    marker = subset_markers,
    output_name = paste0("results_chunk_", i),
    tissue = "lung",
    species = "human"
  )
}
```

**Sources:** [docs/README.md:117-137]()

---

## Platform-Specific Issues

### Windows-Specific Problems

```mermaid
graph TD
    WinIssue["Windows Issue"] --> Type{Issue Type}
    
    Type -->|Install| PathIssue["Python not in PATH"]
    Type -->|Permission| AdminIssue["Permission denied"]
    Type -->|Runtime| EncodingIssue["Unicode encoding errors"]
    
    PathIssue --> PathSol["1. Reinstall Python with 'Add to PATH'<br>2. Manually add to PATH:<br>   System Properties > Environment Variables<br>3. Restart R/RStudio"]
    
    AdminIssue --> AdminSol["1. Run R/RStudio as Administrator (once)<br>2. Or install in user directory:<br>   setup_cassia_env(conda_env='~/cassia_env')"]
    
    EncodingIssue --> EncodingSol["1. Set encoding in R:<br>   Sys.setlocale('LC_ALL', 'English')<br>2. Or use options:<br>   options(encoding='UTF-8')"]
```

**Path Issues:** If Python was installed without "Add to PATH", manually add it:
1. Right-click "This PC" → Properties → Advanced system settings
2. Environment Variables → System variables → Path → Edit
3. Add: `C:\Users\YourUsername\AppData\Local\Programs\Python\Python310` and `...\Python310\Scripts`
4. Restart R/RStudio

**Long Path Issues (Windows 10/11):**
If you see errors about path length, enable long paths:
1. Run `gpedit.msc` as Administrator
2. Navigate to: Computer Configuration → Administrative Templates → System → Filesystem
3. Enable "Enable Win32 long paths"

**Sources:** [CASSIA_R/R/annotator.R:166-171](), [CASSIA_R/R/annotator.R:546-560]()

---

### macOS-Specific Problems

**Issue: Multiple Python Installations Conflict**

macOS often has multiple Python versions (system Python 2.x, system Python 3.x, Homebrew Python, etc.).

**Solution:**
```bash
# Check which Python is being used
which python3
python3 --version

# Install via Homebrew (recommended)
brew install python@3.10

# Make sure brew Python is first in PATH
export PATH="/opt/homebrew/bin:$PATH"  # Apple Silicon
# or
export PATH="/usr/local/bin:$PATH"     # Intel Mac

# Then in R:
library(CASSIA)
setup_cassia_env()
```

**Issue: Xcode Command Line Tools Required**

Some packages require compilation tools.

**Solution:**
```bash
xcode-select --install
```

**Issue: Permission Denied When Installing Packages**

**Solution:**
```bash
# Don't use sudo with pip, use user install:
pip3 install --user virtualenv
```

**Sources:** [CASSIA_R/R/annotator.R:173-180](), [CASSIA_R/R/annotator.R:562-574]()

---

### Linux-Specific Problems

**Issue: Missing System Dependencies**

Different distributions require different packages.

**Ubuntu/Debian:**
```bash
# Complete setup
sudo apt update
sudo apt install -y python3 python3-pip python3-venv python3-dev build-essential
```

**CentOS/RHEL:**
```bash
sudo yum install -y python3 python3-pip python3-devel gcc gcc-c++
```

**Arch Linux:**
```bash
sudo pacman -S python python-pip
```

**Issue: SSL Certificate Errors**

**Solution:**
```bash
# Ubuntu/Debian
sudo apt install ca-certificates
sudo update-ca-certificates

# CentOS/RHEL
sudo yum install ca-certificates
sudo update-ca-trust
```

**Issue: Shared Library Not Found**

**Solution:**
```bash
# Install Python development libraries
sudo apt install libpython3-dev    # Ubuntu/Debian
sudo yum install python3-devel     # CentOS/RHEL
```

**Sources:** [CASSIA_R/R/annotator.R:182-189](), [CASSIA_R/R/annotator.R:576-587]()

---

## Web Application Issues

For users of the web interface at cassia.bio, most troubleshooting is handled automatically by the application. However, some common issues:

### API Key Not Persisting

**Issue:** API keys don't save between sessions.

**Cause:** Browser local storage disabled or cleared.

**Solution:**
1. Check browser settings allow local storage
2. Don't use private/incognito mode
3. Or use account-based storage by signing in with Supabase authentication

The web application uses two storage mechanisms:
- **Local storage** (via Zustand persist middleware): For anonymous users
- **Supabase database** (via `user_api_keys` table): For authenticated users

```mermaid
graph LR
    User["User Action"] --> Auth{"Authenticated?"}
    Auth -->|No| Local["localStorage (Zustand persist)"]
    Auth -->|Yes| Cloud["Supabase user_api_keys table"]
    
    Local --> Encrypt["btoa() encryption"]
    Cloud --> Encrypt
    
    Encrypt --> Store["Store encrypted key"]
```

**Sources:** [docs/cassia_javascript/cassia-web/lib/stores/api-key-store-simple.ts:84-454]()

### File Upload Errors

**Issue:** CSV upload fails or produces incorrect results.

**Common Causes:**
1. File encoding issues (non-UTF-8)
2. Incorrect CSV format
3. Missing required columns

**Solution:**
1. Ensure CSV is UTF-8 encoded
2. Check that required columns are present (see [Input Data Formats](#10.1))
3. Try the example files first to verify the system works

---

## Getting Additional Help

If your issue is not covered here:

1. **Check example files:** Use `loadExampleMarkers()` to verify the system works with known-good data
2. **Consult documentation:** See [Installation and Setup](#2) for detailed configuration
3. **Enable verbose output:** Use `verbose = TRUE` in function calls to see detailed logs
4. **GitHub Issues:** Report bugs at https://github.com/ElliotXie/CASSIA/issues
5. **Contact:** Email xie227@wisc.edu for additional support

**Diagnostic Information to Include:**
```r
# Gather system information
sessionInfo()
reticulate::py_config()
Sys.info()

# Check environment
Sys.getenv("OPENROUTER_API_KEY")  # Should show key length, not actual key
getOption("CASSIA.env_name")
getOption("CASSIA.env_method")
```

**Sources:** [docs/README.md:176-180](), [docs/README_CN.md:168-172]()