import os
from gwflow import Workflow
from gwflow_genomics import BamSample
from gwflow_hmftools_virusbreakend import virusbreakend

inputs = dict(tumor=BamSample("T", "T.bam", "T.bam.bai"), fasta="ref.fa", fai="ref.fa.fai",
            sequence_dict="ref.dict",
            index={k: "ref.fa." + k for k in ("amb", "ann", "bwt", "pac", "sa", "img", "gridsscache")},
            database={k: "virusbreakend/" + k for k in ("hash.k2d", "opts.k2d", "taxo.k2d", "seqid2taxid.map",
                       "taxid10239.nbr", "taxonomy/nodes.dmp", "library/viral/library.fna")})
gwf = Workflow()
task = virusbreakend(**inputs, resources=dict(cores=4, memory="16g", walltime="12:00:00"),
                 image=os.environ.get("WORKFLOW_SIF"))
analysis = gwf.task(task, key="pair")
