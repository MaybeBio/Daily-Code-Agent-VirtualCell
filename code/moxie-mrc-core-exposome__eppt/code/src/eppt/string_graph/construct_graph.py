import pandas as pd
from dataclasses import dataclass
import networkx as nx


@dataclass
class ConstructorConfig:
    """Graph constructor configuration"""

    database_path: str
    alias_path: str
    converted_db_save_path: str
    confidence_threshold: int = 900
    confidence_col: str = "combined_score"


class GraphConstructor:
    def __init__(self, config: ConstructorConfig):
        self.config = config

    def _read_database(self):
        graph_df = pd.read_csv(self.config.database_path, sep=" ")
        self.filt_graph_df = graph_df[
            graph_df[self.config.confidence_col] >= self.config.confidence_threshold
        ]

    def _convert_ensembl_to_entrez(self):
        """Reads supplied alias dataframe, converts from ensembl to entrez gene ID"""

        aliases_df = pd.read_csv(self.config.alias_path, sep="\t")
        entrez_aliases = aliases_df[aliases_df["source"] == "Ensembl_EntrezGene"]

        self.merged_filt_df = self.filt_graph_df.copy()
        col_list = ["protein1", "protein2"]
        entrez_cols = ["entrez1", "entrez2"]

        for original_col, new_col in zip(col_list, entrez_cols):
            self.merged_filt_df = self.merged_filt_df.merge(
                entrez_aliases[["#string_protein_id", "alias"]],
                left_on=original_col,
                right_on="#string_protein_id",
                how="left",
            )
            self.merged_filt_df = self.merged_filt_df.rename(
                columns={"alias": new_col}
            ).drop(columns=["#string_protein_id"])

        self.merged_filt_df = self.merged_filt_df.drop(columns=["protein1", "protein2"])
        self.merged_filt_df = self.merged_filt_df.rename(
            columns={"entrez1": "protein1", "entrez2": "protein2"}
        )
        self.merged_filt_df = self.merged_filt_df.dropna(
            subset=["protein1", "protein2"], how="any"
        )
        self.merged_filt_df = self.merged_filt_df[self.filt_graph_df.columns]

        self.merged_filt_df.to_csv(
            self.config.converted_db_save_path, index=False, sep="\t"
        )

    def _construct_graph(self):
        """Build graph from supplied database

        Returns:
            NetworkX graph object of String database
        """

        GRAPH = nx.from_pandas_edgelist(
            self.merged_filt_df,
            source="protein1",
            target="protein2",
            edge_attr=self.config.confidence_col,
        )
        return GRAPH

    def build_graph(self):
        """Pipeline to generate graph object

        Returns:
           NetworkX graph object of String database
        """

        self._read_database()
        self._convert_ensembl_to_entrez()
        GRAPH = self._construct_graph()

        return GRAPH
