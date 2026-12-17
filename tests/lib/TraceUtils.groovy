// Helpers for the pipeline nf-tests (nf-test adds tests/lib to the classpath)
class TraceUtils {

    // The number of successful tasks: the distinct task_id values of the COMPLETED rows of the
    // trace file nf-test passes with -with-trace (<test dir>/meta/trace.csv, next to outputDir),
    // optionally only those whose name contains nameFilter.
    //
    // Counted by task_id, not by row (nf-test's workflow.trace.succeeded() counts rows), because of
    // a race in Nextflow's trace writer (seen on 26.10.3): TaskPollingMonitor.submit() queues a task
    // before it notifies the submission, so a fast task (e.g. a native exec: task) can complete and
    // be written by TraceFileObserver.onTaskComplete before onTaskSubmit puts its record back, and
    // onFlowComplete then writes it a second time with the same task_id. Once Nextflow no longer
    // writes duplicate rows, workflow.trace.succeeded().size() can be used again.
    static int succeededTaskCount(String outputDir, String nameFilter = null) {
        def trace = new File(new File(outputDir).parentFile, 'meta/trace.csv')
        def lines = trace.readLines().findAll { line -> line.trim() }
        def header = lines[0].split('\t', -1) as List
        def id_col = header.indexOf('task_id')
        def name_col = header.indexOf('name')
        def status_col = header.indexOf('status')
        if ([id_col, name_col, status_col].any { col -> col < 0 }) {
            throw new IllegalStateException("${trace} has no task_id, name or status column: ${header}")
        }
        return lines.drop(1)
            .collect { line -> line.split('\t', -1) }
            .findAll { row -> row[status_col] == 'COMPLETED' && (nameFilter == null || row[name_col].contains(nameFilter)) }
            .collect { row -> row[id_col] }
            .unique()
            .size()
    }
}
