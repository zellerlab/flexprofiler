//
// The gate of the auto downloads (--download_max_parallel auto): the runs of the samplesheet enter the pipeline as
// long as tokens are free, and a sample gives its tokens back once it has been preprocessed (after run merging and
// PathSeq-T2T, when its reads are ready for profiling), so that at most about `tokens` runs are between the start of
// their download and the end of their preprocessing. A sample (the runs merged together: the sample and library
// strategy with --perform_runmerging, else the run) takes one token per run, all of its runs entering together as soon
// as one token is free (the free tokens can go below zero, by fewer than the runs of a sample), and gives them back
// together. A sample left out, as one of its tasks failed and was ignored, gives them back then (IgnoredTaskObserver).
// So a sample is never partly in, and the gate cannot hold a run that a sample in it waits for. The input channel is
// closed once every sample has entered and given its tokens back.
//
// It is called from several threads (the subscribers of the channels), so its methods are synchronized.
//

class TokenGate {
    // the runs, one channel item each, as the samplesheet rows given to READ_DOWNLOAD
    private final groovyx.gpars.dataflow.DataflowQueue queue = new groovyx.gpars.dataflow.DataflowQueue()
    // the samples not yet entered, in the samplesheet order: [ key, [ rows ] ]
    private final ArrayDeque waiting = new ArrayDeque()
    // the samples entered and not yet preprocessed: their number of runs
    private final Map runs = [:]
    private int free
    private boolean started = false
    private boolean closed = false

    TokenGate(int tokens) {
        this.free = tokens
    }

    // the channel of the runs let in
    def channel() {
        return queue
    }

    // the samples of the samplesheet: [ [ key, [ rows ] ] ], let in as long as tokens are free
    synchronized void start(List samples) {
        samples.each { sample -> waiting.add(sample) }
        started = true
        admit()
    }

    // a sample preprocessed: its tokens given back
    synchronized void done(key) {
        if (runs.containsKey(key)) {
            free += runs.remove(key)
            admit()
        }
    }

    private void admit() {
        while (free > 0 && !waiting.isEmpty()) {
            def (key, rows) = waiting.poll()
            runs[key] = rows.size()
            free -= rows.size()
            rows.each { row -> queue.bind(row) }
        }
        if (started && !closed && waiting.isEmpty() && runs.isEmpty()) {
            closed = true
            queue.bind(nextflow.Channel.STOP)
        }
    }
}
