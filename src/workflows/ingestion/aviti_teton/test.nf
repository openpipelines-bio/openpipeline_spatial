nextflow.enable.dsl=2

include { aviti_teton } from params.rootDir + "/target/nextflow/workflows/ingestion/aviti_teton/main.nf"
include { aviti_teton_test } from params.rootDir + "/target/_test/nextflow/test_workflows/ingestion/aviti_teton_test/main.nf"

params.resources_test = params.rootDir + "/resources_test"

workflow test_wf {

  resources_test = file(params.resources_test)

  output_ch = Channel.fromList([
      [
        id: "foo",
        input: resources_test.resolve("aviti/cells2stats_run_tiny"),
        skip_cellprofiler: true,
      ]
    ])
    | map{ state -> [state.id, state] }
    | aviti_teton
    | view { output ->
      assert output.size() == 2 : "outputs should contain two elements; [id, out]"
      def state = output[1]
      assert state instanceof Map : "Output should be a Map."
      state.each { k, v ->
        assert !(v?.toString()?.contains('$id') || v?.toString()?.contains('$key')) :
          "state.$k holds a placeholder path; publish would crash with 'id: unbound variable'"
      }
      assert state.output_cells2stats.isDirectory() : "cells2stats output should be a directory."
      assert state.output_cells2stats.resolve("RawCellStats.parquet").exists() : "cells2stats output should contain RawCellStats.parquet."
      assert state.output_qc_report.toString().endsWith(".html") : "QC report should be an html file. Found: ${state.output_qc_report}"
      assert state.output_h5mu.toString().endsWith(".h5mu") : "Output should be an h5mu file. Found: ${state.output_h5mu}"
      "Output: $output"
    }
    | aviti_teton_test.run(
      fromState: ["input": "output_h5mu"]
    )
    | toSortedList()
    | map { output_list ->
      assert output_list.size() == 1 : "output channel should contain one event"
      assert output_list[0][0] == "foo" : "Output ID should be same as input ID"
    }
}
