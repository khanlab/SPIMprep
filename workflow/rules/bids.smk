import json


rule raw_dataset_desc:
    params:
        dd=config["bids"]["raw"],
    output:
        json=bids_toplevel(root, "dataset_description.json"),
    log:
        "logs/dd_raw.log",
    localrule: True
    run:
        with open(output.json, "w") as outfile:
            json.dump(params.dd, outfile, indent=4)


rule resampled_dataset_desc:
    params:
        dd=config["bids"]["resampled"],
    output:
        json=bids_toplevel(resampled, "dataset_description.json"),
    log:
        "logs/dd_raw.log",
    localrule: True
    run:
        with open(output.json, "w") as outfile:
            json.dump(params.dd, outfile, indent=4)


rule bids_readme:
    input:
        Path(workflow.basedir) / ".." / config["bids"]["readme_md"],
    output:
        bids_toplevel(root, "README.md"),
    log:
        "logs/bids_readme.log",
    localrule: True
    shell:
        "cp {input} {output}"


rule bids_samples_json:
    input:
        Path(workflow.basedir) / ".." / config["bids"]["samples_json"],
    output:
        bids_toplevel(root, "samples.json"),
    log:
        "logs/bids_samples_json.log",
    localrule: True
    shell:
        "cp {input} {output}"


rule create_samples_tsv:
    params:
        samples_df=samples,
    output:
        tsv=bids_toplevel(root, "samples.tsv"),
    log:
        "logs/bids_samples_tsv.log",
    localrule: True
    script:
        "../scripts/create_samples_tsv.py"


rule bids_ignore:
    output:
        bids_toplevel(root, ".bidsignore"),
    log:
        "logs/bids_ignore.log",
    localrule: True
    params:
        patterns=["*.ims"],
    run:
        with open(output[0], "w") as fp:
            fp.write("\n".join(params.patterns) + "\n")
