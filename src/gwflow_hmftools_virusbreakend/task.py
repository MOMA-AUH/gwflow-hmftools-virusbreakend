import shlex
from pathlib import Path

from gwflow import Task, task_template

from .inputs import resolve_image, validate
from .parameters import validate_sample
from .resources import job_budget


@task_template
def virusbreakend(*, tumor, fasta, fai, sequence_dict, index, database, resources, image=None) -> Task:
    """Run nf-core/gridss:2.13.2--1 using the released image or a local override."""
    options, heap = job_budget(resources)

    name = tumor.sample_name
    validate_sample(name)
    staged = {"tumor.bam": tumor.bam, "tumor.bam.bai": tumor.bai,
              "reference.fa": fasta, "reference.fa.fai": fai, "reference.dict": sequence_dict}
    for suffix in ("amb", "ann", "bwt", "pac", "sa", "gridsscache", "img"):
        staged["reference.fa." + suffix] = index[suffix]
    for filename in ("hash.k2d", "opts.k2d", "taxo.k2d", "seqid2taxid.map",
                     "taxid10239.nbr", "taxonomy/nodes.dmp", "library/viral/library.fna"):
        if filename not in database:
            raise ValueError(f"Missing database file {filename}")
    for path, source in database.items():
        if Path(path).is_absolute() or ".." in Path(path).parts or str(Path(path)) != path or path == ".":
            raise ValueError(f"Invalid database path {path}")
        staged["db/" + path] = source
    vcf = f"{name}.virusbreakend.vcf"
    outputs = {"vcf": vcf, "summary": vcf + ".summary.tsv"}
    args = ["virusbreakend", "--gridssargs", f"--jvmheap {heap * 1024 * 1024}",
            "--threads", str(options["cores"]), "--db", "db/", "--output", vcf,
            "--reference", "reference.fa", "tumor.bam"]

    validate(staged)
    task = Task(inputs=list(staged.values()))
    target = task.target("process", inputs=task.inputs, stage_as=staged,
                         outputs=list(outputs.values()), image=resolve_image(image), **options)
    target << shlex.join(args)
    for key, filename in outputs.items():
        task.retain(key, source=target.output(filename), path=filename)
    return task
