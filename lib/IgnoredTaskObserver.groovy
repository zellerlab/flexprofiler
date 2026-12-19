import nextflow.processor.ErrorStrategy
import nextflow.trace.TraceObserverV2
import nextflow.trace.event.TaskEvent

//
// Calls an action for each task that failed and was left out (errorStrategy ignore, e.g. the profile
// zellerlab_large_scale), with the task (nextflow.processor.TaskRun) and its meta map (null if it has none). Nothing
// comes out of such a task, so the channels after it do not tell that its sample is left out. It is used:
// - to give back the tokens of the sample to TokenGate, which otherwise would never close (the profilers come after the
//   gate: their tokens were given back already, and giving them back again does nothing)
// - to list the samples left out of a batch of --large_scale (largeScalePlan)
//
// Nextflow has no public way to add an observer from a pipeline without a plugin: it is added to the private list of the
// session.
//
class IgnoredTaskObserver implements TraceObserverV2 {
    private final Closure action

    IgnoredTaskObserver(Closure action) {
        this.action = action
    }

    // called before any task is submitted
    static void register(session, Closure action) {
        session.@observersV2 = session.@observersV2 + [new IgnoredTaskObserver(action)]
    }

    @Override
    void onTaskComplete(TaskEvent event) {
        def task = event.handler.task
        if (task.errorAction == ErrorStrategy.IGNORE) {
            def meta = task.context.get('meta')
            action.call(task, meta instanceof Map ? meta : null)
        }
    }
}
