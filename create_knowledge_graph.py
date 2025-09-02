from biocypher import BioCypher, FileDownload
from template_package.adapters.example_adapter import (
    ExampleAdapter,
    ExampleAdapterNodeType,
    ExampleAdapterEdgeType,
    ExampleAdapterProteinField,
    ExampleAdapterDiseaseField,
)
from template_package.adapters.adapter_synthetic_proteins import (
    AdapterNodeType,
    AdapterRegulonField,
    # AdapterProteinField,
    AdapterEdgeType,
    Adapter,
)

# Instantiate the BioCypher interface
# You can use `config/biocypher_config.yaml` to configure the framework or
# supply settings via parameters below
bc = BioCypher()

# Download and cache resources (change the directory in the options if needed)
# urls = "https://zenodo.org/records/16745602/files/synthetic_protein_interactions.tsv"
urls = "https://zenodo.org/records/8192729/files/CollecTRI_regulons.csv"
resource = FileDownload(
    # name="protein-protein-interaction-dataset",  # Name of the resource
    name="regulon-regulon-interaction-dataset",
    url_s=urls,  # URL to the resource(s)
    lifetime=7,  # seven days cache lifetime
)
paths = bc.download(resource)  # Downloads to '.cache' by default
print(paths)
# You can use the list of paths returned to read the resource into your adapter

# Choose node types to include in the knowledge graph.
# These are defined in the adapter (`adapter.py`).
# node_types = [
#     ExampleAdapterNodeType.PROTEIN,
#     ExampleAdapterNodeType.DISEASE,
# ]

# Choose protein adapter fields to include in the knowledge graph.
# These are defined in the adapter (`adapter.py`).
# node_fields = [
#     # Proteins
#     ExampleAdapterProteinField.ID,
#     ExampleAdapterProteinField.SEQUENCE,
#     ExampleAdapterProteinField.DESCRIPTION,
#     ExampleAdapterProteinField.TAXON,
#     # Diseases
#     ExampleAdapterDiseaseField.ID,
#     ExampleAdapterDiseaseField.NAME,
#     ExampleAdapterDiseaseField.DESCRIPTION,
# ]
#
# edge_types = [
#     ExampleAdapterEdgeType.PROTEIN_PROTEIN_INTERACTION,
#     ExampleAdapterEdgeType.PROTEIN_DISEASE_ASSOCIATION,
# ]
#
# # Create a protein adapter instance
# adapter = ExampleAdapter(
#     node_types=node_types,
#     node_fields=node_fields,
#     edge_types=edge_types,
#     # we can leave edge fields empty, defaulting to all fields in the adapter
# )

# Choose the node type you want appear in the Knowledge Graph
node_types = [
    # AdapterNodeType.PROTEIN
    AdapterNodeType.REGULON
]

# Choose protein adapter fields to include in the knowledge graph.
node_fields = [
    # AdapterProteinField.ID,
    # AdapterProteinField.PREFERRED_ID,
    # AdapterProteinField.GENE_SYMBOL,
    # AdapterProteinField.NCBI_TAX_ID
    AdapterRegulonField.ID
]

# Choose the node type you want appear in the Knowledge Graph
edge_types = [
    # AdapterEdgeType.PROTEIN_PROTEIN_INTERACTION,
    # AdapterEdgeType.BINDING,
    # AdapterEdgeType.ACTIVATION,
    # AdapterEdgeType.PHOSPHORYLATION,
    # AdapterEdgeType.UBIQUITINATION,
    # AdapterEdgeType.INHIBITION
    AdapterEdgeType.REGULON_REGULON_INTERACTION,
    AdapterEdgeType.PMID,
    AdapterEdgeType.DEFAULT_ACTIVATION,
    AdapterEdgeType.PMID
]

# (there is not code here!) Choose interaction adapter fields to include in the knowledge graph.
# By default, in case of not specifying this, BioCypher will bring all the fields defined in the adapter

# Create an adapter instance
adapter = Adapter(
    csv_path = paths[0],
    node_types=node_types,
    node_fields=node_fields,
    edge_types=edge_types,
)


# Create a knowledge graph from the adapter
bc.write_nodes(adapter.get_nodes())
bc.write_edges(adapter.get_edges())

# Write admin import statement
bc.write_import_call()

# Print summary
bc.summary()
