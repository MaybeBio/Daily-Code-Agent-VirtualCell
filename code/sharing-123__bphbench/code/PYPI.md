# bphbench

bphbench asks whether a numerical representation of single cells still recognises cell lineage in donors, and in an entire study, that the classifier has never encountered. It was written for a benchmark of benign prostatic hyperplasia tissue, with 40,354 cells from 59 donors in eight Gene Expression Omnibus series, and it is offered so that other investigators can extend that work with representations of their own.

```bash
pip install bphbench
```

The package carries the reference cell table, which lists the identifier, donor, study group and marker derived lineage of every cell. Compute an embedding whose rows follow that order and pass both to `evaluate`. The random matrix below only stands in for a real method and should score close to chance.

```python
import numpy as np
import bphbench

cells = bphbench.reference_cells()
embedding = np.random.default_rng(0).normal(size=(len(cells), 50))

report = bphbench.evaluate(embedding, cells)
print(report["internal"]["macro_f1"])
print(report["external"]["macro_f1"])
```

Expression counts are not redistributed with the package. The scripts in the `src` folder of the repository rebuild them from the public series, and the `cell_id` of each row leads back to its source cell.

Cells marked ambiguous are set aside. The remaining development cells are assessed by five fold cross validation in which all the cells of a donor stay together. A logistic regression is then fitted to every development study and applied once to the study group that was withheld, S5 by default. The report also records how well studies mix among neighbouring cells and how clearly the lineages separate. With `detail=True` it adds a confusion matrix, the accuracy for each donor, the relation between confidence and accuracy, and a two dimensional map for inspection.

Your own table can be assessed in the same way if its metadata carry `donor`, `study` and `label`, and the `external` argument names the study to be withheld. From a terminal, the equivalent command reads one CSV file, gzipped or not, holding those three columns and one numeric column for each dimension.

```bash
bphbench my_embedding.csv.gz --external S5 --out report.json
```

The repository also contains the web atlas and a workbench that scores an uploaded embedding in the browser, and installing the package with `pip install "bphbench[server]"` adds the dependencies of the service that runs it.

Contributions that add representations, tissues or evaluation measures are welcome through the [issue tracker](https://github.com/sharing-123/bphbench/issues). Please state which cells took part in fitting, since a method that has seen the withheld study, even without its labels, answers an easier question.

The lineage labels rest on marker genes and have not been reviewed by experts, only one study group is external, and nothing produced by this software should inform the care of patients. The study is registered retrospectively on the [Open Science Framework](https://doi.org/10.17605/OSF.IO/2XPW3), and the release described here is archived on [Zenodo](https://doi.org/10.5281/zenodo.25190671). The code is available under the MIT licence, and the terms that apply to the public data are set out in the NOTICE file of the repository.
