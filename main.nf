// AMR-MICROBIOMA-NEXTFLOW: shotgun ONT de muestras clínicas (esputo, orina).
// Pipeline independiente de clonal-wgs-nextflow (aislados). Se construye por fases.
nextflow.enable.dsl = 2

include { MICROBIOMA } from './workflows/microbioma'

workflow {
    MICROBIOMA()
}
