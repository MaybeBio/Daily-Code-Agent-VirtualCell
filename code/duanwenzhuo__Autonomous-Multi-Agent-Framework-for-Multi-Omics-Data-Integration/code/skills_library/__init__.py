"""
skills_library - 动态生成的技能库

此目录包含由SkillSynthesizerSkill自动生成的技能。
这些技能在系统启动时自动加载到SkillRegistry。

目录结构:
  __init__.py        - 本文件，自动导入机制
  custom_skills.py   - 自动合成的技能存储

注意:
- 此目录中的文件可能被自动修改
- 手动编辑可能在系统重新生成时被覆盖
- 建议在修改前备份重要的自定义技能
"""

import sys
import logging
from pathlib import Path

logger = logging.getLogger("skills_library")

# 获取当前目录
_current_dir = Path(__file__).parent

# 确保当前目录在sys.path中
if str(_current_dir) not in sys.path:
    sys.path.insert(0, str(_current_dir))

# 自动导入所有技能模块
_loaded_modules = []

for _py_file in _current_dir.glob("*.py"):
    if _py_file.name.startswith("_"):
        continue
    
    _module_name = _py_file.stem
    
    try:
        _module = __import__(_module_name)
        _loaded_modules.append(_module_name)
        logger.debug(f"Loaded skill module: {_module_name}")
    except Exception as e:
        logger.warning(f"Failed to import {_module_name}: {e}")

# 导出已加载的模块列表
__all__ = _loaded_modules

def list_custom_skills():
    """列出所有自定义技能模块"""
    return _loaded_modules

def reload_all():
    """重新加载所有自定义技能"""
    import importlib
    
    for module_name in _loaded_modules:
        try:
            module = sys.modules.get(module_name)
            if module:
                importlib.reload(module)
                logger.info(f"Reloaded: {module_name}")
        except Exception as e:
            logger.error(f"Failed to reload {module_name}: {e}")