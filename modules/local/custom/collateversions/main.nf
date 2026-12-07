process CUSTOM_COLLATEVERSIONS {
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    // docker.io/gcfntnu/scanpy:1.11.4
    container "docker.io/gcfntnu/scanpy@sha256:a97059ba131a56b9c0e7b8ddaf41fd7d4d781d0ebb2bd04759d7afc7973c0e44"

    input:
    path(versions, stageAs: 'versions/versions_*.yml')
    val(stage)

    output:
    path("${stage}_software_mqc_versions.yml"), emit: yml

    script:
    template('collateversions.py')

    stub:
    // The same template: it is cheap, and a stub run still shows which versions.yml files arrived
    template('collateversions.py')
}
