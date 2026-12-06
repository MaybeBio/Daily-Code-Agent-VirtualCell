from setuptools import setup, find_packages

setup(
    name="bio-sia",
    version="0.1.0",
    description="Bio-SIA: Autonomous Single-Cell RNA Imputation",
    author="Your Name",
    packages=find_packages(),
    install_requires=[
        "torch>=2.0.0",
        "scanpy>=1.9.0",
        "anndata>=0.9.0",
        "scikit-learn>=1.3.0",
        "transformers>=4.30.0",
        "peft>=0.5.0",
        "trl>=0.7.0",
    ],
    entry_points={
        "console_scripts": [
            "bio-sia=bio_sia.cli:main",
        ],
    },
    python_requires=">=3.10",
)
