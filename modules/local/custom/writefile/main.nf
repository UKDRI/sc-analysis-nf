process CUSTOM_WRITEFILE {
    tag "${name}"
    executor 'local'

    input:
    tuple val(name), val(text)

    output:
    path(name), emit: file

    exec:
    task.workDir.resolve(name).text = text
}
