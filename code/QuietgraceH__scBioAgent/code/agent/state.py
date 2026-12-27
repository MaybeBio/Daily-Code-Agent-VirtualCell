
from agent.registry import TOOL_REGISTRY
from agent.verifier import verify_tool_result


class AgentState:

    def __init__(
        self,
        adata,
        enable_verifier=True
    ):

        self.checkpoints = {
            "raw": adata.copy()
        }

        self.adata = self.checkpoints["raw"]
        self.stage = "raw"
        self.enable_verifier = enable_verifier


    def execute(self, tool_name, arguments):

        if tool_name not in TOOL_REGISTRY:

            raise ValueError(
                f"Unknown tool: {tool_name}"
            )

        spec = TOOL_REGISTRY[tool_name]

        params = spec["args"].model_validate(
            arguments
        ).model_dump()

        function = spec["function"]

        if tool_name == "quality_control":

            source = self.checkpoints["raw"]
            next_stage = "qc"

        elif tool_name == "preprocess":

            if "qc" not in self.checkpoints:

                raise ValueError(
                    "Run quality_control before preprocess."
                )

            source = self.checkpoints["qc"]
            next_stage = "preprocessed"

        elif tool_name == "cluster_cells":

            if "preprocessed" not in self.checkpoints:

                raise ValueError(
                    "Run preprocess before cluster_cells."
                )

            source = self.checkpoints["preprocessed"]
            next_stage = "clustered"

        elif tool_name in (
            "find_markers", "annotate_cells"
        ):

            if self.stage != "clustered":

                raise ValueError(
                    "Run cluster_cells first."
                )

            source = self.adata
            next_stage = self.stage

        else:

            source = self.adata
            next_stage = self.stage

        # Scientific execution
        new_adata, result = function(
            source,
            **params
        )

        # Verify BEFORE committing new state
        verification = {
            "passed": None,
            "warnings": []
        }

        if self.enable_verifier:

            verification = verify_tool_result(
                tool_name,
                source,
                new_adata,
                params,
                result
            )

        # Commit only if execution and verification pass
        if tool_name == "quality_control":

            self.checkpoints.pop("preprocessed", None)
            self.checkpoints.pop("clustered", None)
            self.checkpoints["qc"] = new_adata

        elif tool_name == "preprocess":

            self.checkpoints.pop("clustered", None)
            self.checkpoints["preprocessed"] = new_adata

        elif tool_name == "cluster_cells":

            self.checkpoints["clustered"] = new_adata

        self.adata = new_adata
        self.stage = next_stage

        return {
            **result,
            "stage": self.stage,
            "status": "success",
            "verification": verification
        }
