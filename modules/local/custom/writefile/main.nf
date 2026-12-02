process CUSTOM_WRITEFILE {
    tag "${name}"
    executor 'local'
    // Fixed: the task only writes a text file inside Nextflow. Without these it inherits the
    // generic process resources, which the local executor checks against the host.
    cpus 1
    memory 100.MB

    input:
    tuple val(name), val(text)

    output:
    path(name), emit: file

    exec:
    task.workDir.resolve(name).text = text
}
