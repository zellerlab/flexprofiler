import nextflow.processor.ErrorStrategy
import nextflow.trace.TraceObserverV2
import nextflow.trace.event.TaskEvent

//
// Gives back to a TokenGate the tokens of the samples left out: those of a task that failed with the errorStrategy
// ignore (e.g. the profile zellerlab_large_scale). Nothing comes out of such a task, so its sample never gets to the end
// of the preprocessing, where the tokens are given back otherwise, and the gate would never close. The tasks after it
// (the profilers) are ignored too, harmlessly: the tokens of a sample are given back only once.
//
// Nextflow has no public way to add an observer from a pipeline without a plugin: it is added to the private list of the
// session.
//
class TokenGateObserver implements TraceObserverV2 {
    private final TokenGate gate
    // the key of the sample in the gate, from the meta map of a task
    private final Closure key

    TokenGateObserver(TokenGate gate, Closure key) {
        this.gate = gate
        this.key = key
    }

    // called before any task is submitted
    static void register(session, TokenGate gate, Closure key) {
        session.@observersV2 = session.@observersV2 + [new TokenGateObserver(gate, key)]
    }

    @Override
    void onTaskComplete(TaskEvent event) {
        def task = event.handler.task
        if (task.errorAction != ErrorStrategy.IGNORE) {
            return
        }
        def meta = task.context.get('meta')
        if (meta instanceof Map) {
            gate.done(key.call(meta))
        }
    }
}
