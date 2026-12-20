from model.string_graph.construct_graph import ConstructorConfig, GraphConstructor


# 10090 is mouse, 9060 is human
def main():
    config = ConstructorConfig(
        database_path="path/to/9606.protein.links.detailed.v12.0.txt",
        alias_path="path/to/9606.protein.aliases.v12.0.txt",
        converted_db_save_path="path/to/entrez_human_detailed.txt",
        confidence_threshold=0,
        confidence_col="combined_score",
    )

    pipeline = GraphConstructor(config)
    pipeline.build_graph()


if __name__ == "__main__":
    main()
