nextflow.enable.dsl=2

include { aviti_teton_process_samples } from params.rootDir + "/target/nextflow/workflows/multiomics/aviti_teton_process_samples/main.nf"
include { from_cells2stats_to_h5mu } from params.rootDir + "/target/nextflow/convert/from_cells2stats_to_h5mu/main.nf"
include { aviti_teton_process_samples_test } from params.rootDir + "/target/_test/nextflow/test_workflows/multiomics/aviti_teton_process_samples_test/main.nf"

params.resources_test = params.rootDir + "/resources_test"

workflow test_wf {

  resources_test = file(params.resources_test)

  // Two samples: the on-instrument output of a run and the output of an offline cells2stats run.
  output_ch = Channel.fromList([
      [
        id: "instrument",
        input: resources_test.resolve("aviti/teton_cells2stats_tiny"),
      ],
      [
        id: "offline",
        input: resources_test.resolve("aviti/cells2stats_output_tiny"),
      ],
    ])
    | map{ state -> [state.id, state] }
    | from_cells2stats_to_h5mu.run(
      fromState: ["input": "input"],
      args: ["obsm_unassigned_targets": "unassigned_targets"],
      toState: ["input": "output"]
    )
    | aviti_teton_process_samples
    | view { output ->
      assert output.size() == 2 : "outputs should contain two elements; [id, out]"
      assert output[1] instanceof Map : "Output should be a Map."
      assert output[1].output.toString().endsWith(".h5mu") : "Output should be an h5mu file. Found: ${output[1].output}"
      "Output: $output"
    }
    | aviti_teton_process_samples_test.run(
      fromState: ["input": "output"]
    )
    | toSortedList()
    | map { output_list ->
      assert output_list.size() == 1 : "output channel should contain one event"
      assert output_list[0][0] == "merged" : "Output ID should be 'merged'"
    }
}
