import os
from enum import Enum, auto
from functools import lru_cache
from itertools import chain
from typing import Optional, Generator
from pathlib import Path

import pandas as pd
from biocypher import BioCypher
from biocypher._logger import logger

CSV_FILE_PATH_SYNTHETIC_PROTEINS = Path("./cache/synthetic_protein_interactions.tsv")
CSV_FILE_PATH_COLLECTRI = Path("./cache/CollecTRI_regulons.csv")


class AdapterNodeType(Enum):
    """
    Define types of nodes the adapter can provide.
    """

    # PROTEIN = auto()
    GENE = auto()
    TRANSCRIPTION_FACTOR = auto()


class AdapterRegulonField(Enum):
    """
    Define possible fields the adapter can provide for regulons.
    """

    # ID = "id"
    GENE_SYMBOL = "symbol"


class AdapterProteinField(Enum):
    """
    Define possible fields the adapter can provide for proteins.
    """

    ID = "id"
    PREFERRED_ID = "preferred_id"
    GENE_SYMBOL = "genesymbol"
    NCBI_TAX_ID = "ncbi_tax_id"


class AdapterEdgeType(Enum):
    """
    Enum for the types of the protein adapter.
    """

    # PROTEIN_PROTEIN_INTERACTION = "protein_protein_interaction"
    # BINDING = "binding"
    # ACTIVATION = "activation"
    # PHOSPHORYLATION = "phosphorylation"
    # UBIQUITINATION = "ubiquitination"
    # INHIBITION = "inhibition"

    TRANSCRIPTIONAL_REGULATION = "regulates"


class AdapterRegulonRegulonEdgeField(Enum):
    """
    Define possible fields the adapter can provide for regulon-regulon edges.
    """

    WEIGHT = "weight"
    RESOURCES = "resources"
    REFERENCES = "references"
    SIGN_DECISION = "sign_decision"


class AdapterProteinProteinEdgeField(Enum):
    """
    Define possible fields the adapter can provide for protein-protein edges.
    """

    INTERACTION_TYPE = "interaction_type"
    INTERACTION_SOURCE = "interaction_source"
    IS_STIMULATION = "is_stimulation"
    IS_INHIBITION = "is_inhibition"
    CONSENSUS_DIRECTION = "consensus_direction"
    CONSENSUS_STIMULATION = "consensus_stimulation"
    CONSENSUS_INHIBITION = "consensus_inhibition"


class Adapter:
    def __init__(
            self,
            csv_path: str = CSV_FILE_PATH_COLLECTRI,
            node_types: Optional[list] = None,
            node_fields: Optional[list] = None,
            edge_types: Optional[list] = None,
            edge_fields: Optional[list] = None,
    ):
        self.csv_path = csv_path
        self._set_types_and_fields(node_types, node_fields, edge_types, edge_fields)

    def _read_csv(self) -> pd.DataFrame:
        """
        Reads and validates the TSV file.
        Returns:
            pd.DataFrame: DataFrame containing the TSV data.
        Raises:
            FileNotFoundError: If the file does not exist.
            ValueError: If required columns are missing.
        """
        if not Path(self.csv_path).exists():
            logger.error(f"CSV file not found: {self.csv_path}")
            raise FileNotFoundError(f"CSV file not found: {self.csv_path}")
        df = pd.read_csv(self.csv_path, sep=",", header=0)
        required_columns = [
            'source', 'target', 'weight', 'resources',
            'references', 'sign_decision'
        ]
        missing = [col for col in required_columns if col not in df.columns]
        if missing:
            logger.error(f"Missing columns in CSV: {missing}")
            raise ValueError(f"CSV must contain columns: {missing}")
        return df

    def get_nodes(self) -> 'Generator[tuple[str, str, dict], None, None]':
        """
        Yields node tuples for node types specified in the adapter constructor.

        Returns:
            Generator[tuple[str, str, dict], None, None]:
                Each tuple is (id, label, properties).
        """
        logger.info("Reading nodes.")
        df = self._read_csv()
        self.genes = df["target"].unique()
        self.tf = df["source"].unique()

        # Generator for nodes in the `source` column
        for node_id in self.tf:
            id = self._prefix(node_id)
            # input_label = "uniprot_protein"
            input_label = "transcription factor"

            properties = {
                'name': node_id
            }

            yield (
                id,
                input_label,
                properties
            )

        # Generator for nodes in the `target` column
        for node_id in self.genes:
            id = self._prefix(node_id)
            # input_label = "uniprot_protein"
            input_label = "gene"

            properties = {
                'name': node_id
            }

            yield (
                id,
                input_label,
                properties
            )

    def get_edges(self) -> 'Generator[tuple[str, str, str, str, dict], None, None]':
        """
        Yields edge tuples for edge types specified in the adapter constructor.

        Returns:
            Generator[tuple[str, str, str, str, dict], None, None]:
                Each tuple is (id, source, target, type, properties).
        """
        logger.info("Generating edges.")
        df = self._read_csv()

        for row in df.itertuples(index=False):
            # Concatenate source and target, i.e., "SOD1EGFR"
            id = f"{row.source}{row.target}"

            source = self._prefix(row.source)

            target = self._prefix(row.target)

            # type = row.type
            relationship_label = "transcriptional regulation"

            properties = {
                'resources': row.resources,
                'references': row.references,
                'sign_decision': row.sign_decision,
            }
            properties["activation_or_inhibition"] = (
                "activation" if row.weight > 0 else "inhibition"
            )

            yield (
                id,
                source,
                target,
                relationship_label,
                properties
            )

    def get_node_count(self) -> int:
        """
        Returns the number of nodes generated by the adapter.

        Returns:
            int: Number of nodes generated.
        """
        return sum(1 for _ in self.get_nodes())

    def _set_types_and_fields(self, node_types, node_fields, edge_types, edge_fields) -> None:
        """
        Sets the node and edge types and fields for the adapter.

        Args:
            node_types (Optional[list]): List of node types.
            node_fields (Optional[list]): List of node fields.
            edge_types (Optional[list]): List of edge types.
            edge_fields (Optional[list]): List of edge fields.
        """
        if node_types:
            self.node_types = node_types
        else:
            self.node_types = [type for type in AdapterNodeType]

        if node_fields:
            self.node_fields = node_fields
        else:
            self.node_fields = [
                field
                for field in chain(
                    # AdapterProteinField,
                    AdapterRegulonField,
                )
            ]

        if edge_types:
            self.edge_types = edge_types
        else:
            self.edge_types = [type for type in AdapterEdgeType]

        if edge_fields:
            self.edge_fields = edge_fields
        else:
            self.edge_fields = [field for field in AdapterRegulonRegulonEdgeField]

    @lru_cache(maxsize=None)
    def _prefix(self, string):
        return f"hgnc.symbol:{string}"
