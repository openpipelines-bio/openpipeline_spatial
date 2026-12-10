nextflow.enable.dsl=2

include { banksy_leiden } from params.rootDir + "/target/nextflow/workflows/spatial_domains/banksy_leiden/main.nf"
include { banksy_leiden_test } from params.rootDir + "/target/_test/nextflow/test_workflows/spatial_domains/banksy_leiden_test/main.nf"

params.resources_test = params.rootDir + "/resources_test"

workflow test_wf {

  resources_test = file(params.resources_test)

  output_ch =
    Channel.fromList([
      [
        id: "cosmx",
        input: resources_test.resolve("cosmx/Lung5_tiny_processed.h5mu"),
        layer: "log_normalized",
        var_input: "filter_with_hvg",
        k_geom: 15,
        pca_dims: 10,
        leiden_resolution: [0.5, 1.0],
      ],
      [
        id: "visium",
        input: resources_test.resolve("visium/visium_tiny_processed.h5mu"),
        layer: "log_normalized",
        var_input: "filter_with_hvg",
        k_geom: 6,
        pca_dims: 10,
        leiden_resolution: [0.5, 1.0],
      ]
    ])
    | map { state -> [state.id, state] }
    | banksy_leiden
    | view { output ->
      assert output.size() == 2 : "Outputs should contain two elements; [id, state]"

      def id = output[0]
      assert id in ["cosmx", "visium"]

      def state = output[1]
      assert state instanceof Map : "State should be a map. Found: ${state}"
      assert state.containsKey("output") : "Output should contain key 'output'."
      assert state.output.isFile() : "'output' should be a file."
      assert state.output.toString().endsWith(".h5mu") : "Output file should end with '.h5mu'. Found: ${state.output}"

      "Output: $output"
    }
    | banksy_leiden_test.run(
      fromState: [
        "input": "output"
      ]
    )
    | toSortedList({a, b -> a[0] <=> b[0]})
    | map { output_list ->
      assert output_list.size() == 2 : "output channel should contain 2 events"
    }
}
