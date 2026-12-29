# Logic to prepare output directories and dynamically configure the job and resource files

import os

# Dynamically format string parameters in config using dataset, genome_build/build, and db_name
_dataset_val = config.get("dataset", "DATASET")
_build_val = config.get("genome_build", config.get("build", "hg38"))

_viral_db_val = config.get("viral_database_file", "HumanViral_Reference_02-07-2022.fa")
_db_name_val = os.path.splitext(os.path.basename(_viral_db_val))[0]
if _db_name_val.endswith(".fa"):
    _db_name_val = _db_name_val[:-3]
config["db_name"] = _db_name_val

for _k, _v in list(config.items()):
    if isinstance(_v, str) and ("{dataset}" in _v or "{build}" in _v or "{genome_build}" in _v or "{db_name}" in _v):
        config[_k] = _v.format(dataset=_dataset_val, genome_build=_build_val, build=_build_val, db_name=_db_name_val)

phase_val = str(config.get("phase", "")).strip()
if not phase_val or phase_val.lower() in ["none", "0", ""]:
    phase_part = ""
else:
    clean_phase = phase_val[5:] if phase_val.lower().startswith("phase") else phase_val
    if clean_phase.replace("-", "").isdigit():
        phase_part = f"phase{clean_phase}/"
    else:
        phase_part = f"{phase_val}/"

project_val = str(config.get("project", "")).strip()
project_part = f"{project_val}/" if project_val and project_val.lower() not in ["none", "base", ""] else ""

rule create_output_directory:
    """
    Initializes the target unmapped output directory on GCS using gsutil if not already initialized.
    """
    input:
        placeholder=config["placeholder_file"],
        config_file="config/ssc_config.yaml"
    output:
        token="config/unmapped_dir.created"
    shell:
        """
        TARGET_PATH="gs://{config[output_bucket]}/{config[unmapped_out_dirname]}/{phase_part}{project_part}test.txt"
        if ! gsutil -q stat "$TARGET_PATH"; then
            gsutil cp {input.placeholder} "$TARGET_PATH"
        fi
        touch {output.token}
        """

rule generate_job_file:
    """
    Generates the final ssc_unmapped.job file from ssc_unmapped.job.template inside the config directory
    by substituting variables defined in the Snakemake configuration.
    """
    input:
        template="config/ssc_unmapped.job.template",
        config_file="config/ssc_config.yaml"
    output:
        job="config/ssc_unmapped.job"
    run:
        with open(input.template, "r") as f:
            content = f.read()
        
        # Safely replace placeholders without affecting bash variable references (e.g. ${PHASE})
        formatted_content = (
            content.replace("{dataset}", str(config.get("dataset", "DATASET")))
            .replace("{phase}", str(config["phase"]))
            .replace("{project}", str(config["project"]))
            .replace("{ref_cram_decoder}", str(config["ref_cram_decoder"]) if os.path.isabs(str(config["ref_cram_decoder"])) or os.path.exists(str(config["ref_cram_decoder"])) else os.path.join(config["ref_dir"], config["ref_cram_decoder"]))
            .replace("{data_dir}", str(config["data_dir"]))
            .replace("{data_subdir}", str(config.get("data_subdir", "")))
            .replace("{input_keyword}", str(config.get("input_keyword", "final")))
            .replace("{input_suffix}", str(config.get("input_suffix", "cram")))
            .replace("{output_dir}", str(config["output_dir"]))
            .replace("{output_bucket}", str(config["output_bucket"]))
            .replace("{unmapped_out_dirname}", str(config["unmapped_out_dirname"]))
            .replace("{unmapped_jobexec_dirname}", str(config["unmapped_jobexec_dirname"]))
            .replace("{machine_type}", str(config.get("machine_type", "n2-standard-16")))
            .replace("{samtools_threads}", str(config.get("samtools_threads", min(16, int(config.get("threads", 4))))))
        )
        
        with open(output.job, "w") as f:
            f.write(formatted_content)

rule generate_resources_config:
    """
    Generates module-specific batch_jobexec resource config files from template.
    """
    input:
        template="config/batch_jobexec_resources.config.template",
        config_file="config/ssc_config.yaml"
    output:
        resources_config="config/batch_jobexec_resources.config",
        unmapped_config="config/batch_jobexec_unmapped.config",
        vironator_config="config/batch_jobexec_vironator.config",
        reporting_config="config/batch_jobexec_reporting.config",
        coverage_config="config/batch_jobexec_coverage.config",
        flag_comparison_config="config/batch_jobexec_flag_comparison.config",
        refinement_config="config/batch_jobexec_refinement.config",
        discordant_config="config/batch_jobexec_discordant.config",
        human_alignment_config="config/batch_jobexec_human_alignment.config",
        kraken_config="config/batch_jobexec_kraken.config",
        kraken_build_config="config/batch_jobexec_kraken_build.config",
        index_build_config="config/batch_jobexec_index_build.config"
    run:
        with open(input.template, "r") as f:
            template_content = f.read()
        
        base_sub = (
            template_content.replace("{output_bucket}", str(config["output_bucket"]))
            .replace("{data_bucket}", str(config["data_bucket"]))
            .replace("{gcp_account}", str(config["gcp_account"]))
            .replace("{pi}", str(config["pi"]))
            .replace("{pau}", str(config["pau"]))
            .replace("{task_name}", str(config["task_name"]))
            .replace("{machine_type}", str(config.get("machine_type", "n2-standard-64")))
            .replace("{threads}", str(config.get("threads", 64)))
            .replace("{memory}", str(config.get("memory", 256)))
            .replace("{nodes}", str(config.get("nodes", 3000)))
            .replace("{storage}", str(config.get("storage", 0)))
            .replace("{boot_storage}", str(config.get("boot_storage", 50)))
        )
        
        ds = str(config.get("dataset", "DATASET"))
        gb = str(config.get("genome_build", "hg38"))

        def resolve_jobexec(name_key, default_name):
            val = str(config.get(name_key, default_name))
            return val.replace("{dataset}", ds).replace("{genome_build}", gb)

        # 1. Unmapped config
        unmapped_content = base_sub.replace("{jobexec_dirname}", resolve_jobexec("unmapped_jobexec_dirname", "jobexec_unmapped"))
        with open(output.unmapped_config, "w") as f:
            f.write(unmapped_content)

        # 2. VIROnator config
        vironator_content = base_sub.replace("{jobexec_dirname}", resolve_jobexec("vironator_jobexec_dirname", "jobexec_vironator"))
        with open(output.vironator_config, "w") as f:
            f.write(vironator_content)

        # 3. Reporting config
        reporting_content = base_sub.replace("{jobexec_dirname}", resolve_jobexec("reporting_jobexec_dirname", "jobexec_reporting"))
        with open(output.reporting_config, "w") as f:
            f.write(reporting_content)

        # 4. Coverage config
        coverage_content = base_sub.replace("{jobexec_dirname}", resolve_jobexec("coverage_jobexec_dirname", "jobexec_coverage"))
        with open(output.coverage_config, "w") as f:
            f.write(coverage_content)

        # 5. Flag Comparison config
        flag_comparison_content = base_sub.replace("{jobexec_dirname}", resolve_jobexec("flag_comparison_jobexec_dirname", "jobexec_flag_comparison"))
        with open(output.flag_comparison_config, "w") as f:
            f.write(flag_comparison_content)

        # 6. Refinement config
        refinement_content = base_sub.replace("{jobexec_dirname}", resolve_jobexec("refinement_jobexec_dirname", "jobexec_refinement"))
        with open(output.refinement_config, "w") as f:
            f.write(refinement_content)

        # 7. Discordant config
        discordant_content = base_sub.replace("{jobexec_dirname}", resolve_jobexec("discordant_jobexec_dirname", "jobexec_discordant"))
        with open(output.discordant_config, "w") as f:
            f.write(discordant_content)

        # 8. Human Genome Alignment config
        human_alignment_content = base_sub.replace("{jobexec_dirname}", resolve_jobexec("human_alignment_jobexec_dirname", "jobexec_human_alignment"))
        with open(output.human_alignment_config, "w") as f:
            f.write(human_alignment_content)

        # 9. Kraken2 Taxonomic Profiling config
        kraken_content = base_sub.replace("{jobexec_dirname}", resolve_jobexec("kraken_jobexec_dirname", "jobexec_kraken"))
        with open(output.kraken_config, "w") as f:
            f.write(kraken_content)

        # 10. Kraken2 Custom Database Build config
        kb_machine = str(config.get("kraken_build_machine_type", config.get("machine_type", "n2-standard-128")))
        kb_threads = str(config.get("kraken_build_threads", config.get("threads", 128)))
        kb_memory = str(config.get("kraken_build_memory", config.get("memory", 512)))
        kb_nodes = str(config.get("kraken_build_nodes", config.get("nodes", 11000)))
        kb_storage = str(config.get("kraken_build_storage", config.get("storage", 6000)))
        kb_boot_storage = str(config.get("kraken_build_boot_storage", config.get("boot_storage", 250)))
        kb_task = str(config.get("kraken_build_task_name", "kraken2_db_build"))

        kraken_build_sub = (
            template_content.replace("{output_bucket}", str(config["output_bucket"]))
            .replace("{data_bucket}", str(config["data_bucket"]))
            .replace("{gcp_account}", str(config["gcp_account"]))
            .replace("{pi}", str(config["pi"]))
            .replace("{pau}", str(config["pau"]))
            .replace("{task_name}", kb_task)
            .replace("{machine_type}", kb_machine)
            .replace("{threads}", kb_threads)
            .replace("{memory}", kb_memory)
            .replace("{nodes}", kb_nodes)
            .replace("{storage}", kb_storage)
            .replace("{boot_storage}", kb_boot_storage)
        )
        kraken_build_content = kraken_build_sub.replace("{jobexec_dirname}", resolve_jobexec("kraken_build_jobexec_dirname", "jobexec_kraken_build_{dataset}_{genome_build}"))
        with open(output.kraken_build_config, "w") as f:
            f.write(kraken_build_content)

        # 11. Reference Index Build config
        ib_machine = str(config.get("machine_type", "n2-standard-16"))
        ib_threads = str(config.get("threads", 16))
        ib_memory = str(config.get("memory", 64))
        ib_nodes = str(config.get("nodes", 11000))
        ib_storage = str(config.get("storage", 0))
        ib_boot_storage = str(config.get("boot_storage", 0))
        ib_task = str(config.get("index_build_task_name", "ref_index_build"))

        index_build_sub = (
            template_content.replace("{output_bucket}", str(config["output_bucket"]))
            .replace("{data_bucket}", str(config["data_bucket"]))
            .replace("{gcp_account}", str(config["gcp_account"]))
            .replace("{pi}", str(config["pi"]))
            .replace("{pau}", str(config["pau"]))
            .replace("{task_name}", ib_task)
            .replace("{machine_type}", ib_machine)
            .replace("{threads}", ib_threads)
            .replace("{memory}", ib_memory)
            .replace("{nodes}", ib_nodes)
            .replace("{storage}", ib_storage)
            .replace("{boot_storage}", ib_boot_storage)
        )
        index_build_content = index_build_sub.replace("{jobexec_dirname}", resolve_jobexec("index_build_jobexec_dirname", "jobexec_index_build_{genome_build}"))
        with open(output.index_build_config, "w") as f:
            f.write(index_build_content)

        # Active default config based on active module switch
        if config.get("index_build_module", "off") == "on":
            active_content = index_build_content
        elif (config.get("kraken_profiling_submodule", "off") == "on" or config.get("kraken_module", "off") == "on"):
            active_content = kraken_content
        elif config.get("kraken_build_submodule", "off") == "on":
            active_content = kraken_build_content
        elif config.get("human_alignment_module", "off") == "on":
            active_content = human_alignment_content
        elif config.get("discordant_module", "off") == "on":
            active_content = discordant_content
        elif config.get("refinement_module", "off") == "on":
            active_content = refinement_content
        elif config.get("flag_comparison_module", "off") == "on":
            active_content = flag_comparison_content
        elif config.get("coverage_module", "off") == "on":
            active_content = coverage_content
        elif config.get("reporting_module", "off") == "on":
            active_content = reporting_content
        elif config.get("viral_db_alignment", "off") == "on":
            active_content = vironator_content
        else:
            active_content = unmapped_content
            
        with open(output.resources_config, "w") as f:
            f.write(active_content)

rule create_vironator_directory:
    """
    Initializes the target vironator output directory on GCS using gsutil if not already initialized.
    """
    input:
        placeholder=config["placeholder_file"],
        config_file="config/ssc_config.yaml"
    output:
        token="config/vironator_dir.created"
    shell:
        """
        TARGET_PATH="gs://{config[output_bucket]}/{config[vironator_out_dirname]}/{phase_part}{project_part}test.txt"
        if ! gsutil -q stat "$TARGET_PATH"; then
            gsutil cp {input.placeholder} "$TARGET_PATH"
        fi
        touch {output.token}
        """

rule generate_align_job_file:
    """
    Generates the final ssc_alignment.job file from ssc_alignment.job.template inside the config directory
    by substituting variables defined in the Snakemake configuration.
    """
    input:
        template="config/ssc_alignment.job.template",
        config_file="config/ssc_config.yaml"
    output:
        job="config/ssc_alignment.job"
    run:
        import shutil, subprocess
        # Auto-sync repository scripts and db_metadata to shared output_dir mount (/mnt/disks/staff)
        staff_scripts = os.path.join(config["output_dir"], "scripts")
        staff_metadata = os.path.join(config["output_dir"], "db_metadata")
        try:
            os.makedirs(staff_scripts, exist_ok=True)
            os.makedirs(staff_metadata, exist_ok=True)
            if os.path.exists("scripts"):
                shutil.copytree("scripts", staff_scripts, dirs_exist_ok=True)
            if os.path.exists("config/db_metadata"):
                shutil.copytree("config/db_metadata", staff_metadata, dirs_exist_ok=True)
        except Exception:
            # Fallback to gsutil if local /mnt/disks mount is restricted on head node
            bucket = config.get("output_bucket")
            if bucket:
                subprocess.run(f"gsutil -q cp scripts/* gs://{bucket}/scripts/ 2>/dev/null || true", shell=True)
                subprocess.run(f"gsutil -q cp config/db_metadata/*.* gs://{bucket}/db_metadata/ 2>/dev/null || true", shell=True)

        with open(input.template, "r") as f:
            content = f.read()
        
        # Safely replace placeholders without affecting bash variable references (e.g. ${PHASE})
        formatted_content = (
            content.replace("{dataset}", str(config.get("dataset", "DATASET")))
            .replace("{phase}", str(config["phase"]))
            .replace("{project}", str(config["project"]))
            .replace("{output_bucket}", str(config["output_bucket"]))
            .replace("{output_dir}", str(config["output_dir"]))
            .replace("{ref_cram_decoder}", str(config["ref_cram_decoder"]) if os.path.isabs(str(config["ref_cram_decoder"])) or os.path.exists(str(config["ref_cram_decoder"])) else os.path.join(config["ref_dir"], config["ref_cram_decoder"]))
            .replace("{ref_human_full}", os.path.join(config["ref_dir"], config["ref_human_full"]))
            .replace("{ref_human_no_ebv}", os.path.join(config["ref_dir"], config["ref_human_no_ebv"]))
            .replace("{ref_viral_base}", os.path.join(config["ref_dir"], config.get("ref_viral_base", "HumanViral_Reference_02-07-2022.fa")))
            .replace("{ref_plasmids}", os.path.join(config["ref_dir"], config.get("ref_plasmids", "SnapGene_plasmids_modified.fa")))
            .replace("{ref_mouse}", os.path.join(config["ref_dir"], config.get("ref_mouse", "mm39_ms_modified.fa")))
            .replace("{ref_vir_cont}", os.path.join(config["ref_dir"], config.get("ref_vir_cont", config.get("ref_viral", "HumanViral_Reference_02-07-2022_SnapGene_plasmids_modified_mm39_ms_modified.fa"))))
            .replace("{ref_combined_default}", os.path.join(config["ref_dir"], config["ref_combined_default"]))
            .replace("{ref_decoy}", os.path.join(config["ref_dir"], config["ref_decoy"]))
            .replace("{ref_rna}", os.path.join(config["ref_dir"], config["ref_rna"]))
            .replace("{viral_contigs_path}", os.path.join(config["ref_dir"], config["viral_contigs_file"]))
            .replace("{viral_bed_path}", os.path.join(config["ref_dir"], config["viral_bed_file"]))
            .replace("{plasmid_contigs_path}", os.path.join(config["ref_dir"], config.get("plasmid_contigs_file", "SnapGene_modified.renamed.contigs.txt")))
            .replace("{mouse_contigs_path}", os.path.join(config["ref_dir"], config.get("mouse_contigs_file", "mm39_modified.renamed.contigs.txt")))
            .replace("{contamination_quantification}", str(config.get("contamination_quantification", "off")))
            .replace("{contamination_min_mapq}", str(config.get("contamination_min_mapq", 20)))
            .replace("{contamination_max_nm}", str(config.get("contamination_max_nm", 3)))
            .replace("{contamination_min_len}", str(config.get("contamination_min_len", 50)))
            .replace("{bwa_bin}", str(config["bwa_bin"]))
            .replace("{bwa_threads}", str(config.get("bwa_threads", config.get("threads", 20))))
            .replace("{samtools_threads}", str(config.get("samtools_threads", min(16, int(config.get("threads", 8))))))
            .replace("{python_bin}", str(config.get("python_bin", "python3")))
            .replace("{exogene_python_dir}", str(config["scripts_dir"]))
            .replace("{init_ref_script_path}", os.path.join(config["scripts_dir"], config["init_ref_script"]))
            .replace("{combined_refs_dir_path}", os.path.normpath(os.path.join(config["ref_dir"], config.get("combined_refs_dir", ""))))
            .replace("{align_and_filter}", str(config.get("align_and_filter", "on")))
            .replace("{align_only}", str(config.get("align_only", "off")))
            .replace("{filter_only}", str(config.get("filter_only", "off")))
            .replace("{dual_mode}", str(config.get("dual_mode", "on")))
            .replace("{unmapped_out_dirname}", str(config["unmapped_out_dirname"]))
            .replace("{vironator_out_dirname}", str(config["vironator_out_dirname"]))
            .replace("{unmapped_jobexec_dirname}", str(config["unmapped_jobexec_dirname"]))
            .replace("{vironator_jobexec_dirname}", str(config["vironator_jobexec_dirname"]))
            .replace("{machine_type}", str(config.get("machine_type", "n2-standard-16")))
        )
        
        with open(output.job, "w") as f:
            f.write(formatted_content)

rule create_reports_directory:
    """
    Initializes the target reports output directory on GCS using gsutil if not already initialized.
    """
    input:
        placeholder=config["placeholder_file"],
        config_file="config/ssc_config.yaml"
    output:
        token="config/reports_dir.created"
    shell:
        """
        TARGET_PATH="gs://{config[output_bucket]}/{config[reports_out_dirname]}/{phase_part}{project_part}test.txt"
        if ! gsutil -q stat "$TARGET_PATH"; then
            gsutil cp {input.placeholder} "$TARGET_PATH"
        fi
        touch {output.token}
        """

rule create_coverage_directory:
    """
    Initializes the target coverage output directory on GCS using gsutil if not already initialized.
    """
    input:
        placeholder=config["placeholder_file"],
        config_file="config/ssc_config.yaml"
    output:
        token="config/coverage_dir.created"
    shell:
        """
        TARGET_PATH="gs://{config[output_bucket]}/{config[coverage_out_dirname]}/{phase_part}{project_part}test.txt"
        if ! gsutil -q stat "$TARGET_PATH"; then
            gsutil cp {input.placeholder} "$TARGET_PATH"
        fi
        touch {output.token}
        """

rule generate_reporting_job_file:
    """
    Generates the final ssc_reporting.job file from ssc_reporting.job.template inside the config directory
    by substituting variables defined in the Snakemake configuration.
    """
    input:
        template="config/ssc_reporting.job.template",
        config_file="config/ssc_config.yaml"
    output:
        job="config/ssc_reporting.job"
    run:
        import shutil, subprocess
        # Auto-sync repository scripts and db_metadata to shared output_dir mount (/mnt/disks/staff)
        staff_scripts = os.path.join(config["output_dir"], "scripts")
        staff_metadata = os.path.join(config["output_dir"], "db_metadata")
        try:
            os.makedirs(staff_scripts, exist_ok=True)
            os.makedirs(staff_metadata, exist_ok=True)
            if os.path.exists("scripts"):
                shutil.copytree("scripts", staff_scripts, dirs_exist_ok=True)
            if os.path.exists("config/db_metadata"):
                shutil.copytree("config/db_metadata", staff_metadata, dirs_exist_ok=True)
        except Exception:
            bucket = config.get("output_bucket")
            if bucket:
                subprocess.run(f"gsutil -q cp scripts/* gs://{bucket}/scripts/ 2>/dev/null || true", shell=True)
                subprocess.run(f"gsutil -q cp config/db_metadata/*.* gs://{bucket}/db_metadata/ 2>/dev/null || true", shell=True)

        with open(input.template, "r") as f:
            content = f.read()
        
        formatted_content = (
            content.replace("{dataset}", str(config.get("dataset", "DATASET")))
            .replace("{phase}", str(config["phase"]))
            .replace("{project}", str(config["project"]))
            .replace("{output_bucket}", str(config["output_bucket"]))
            .replace("{output_dir}", str(config["output_dir"]))
            .replace("{ref_human_full}", os.path.join(config["ref_dir"], config["ref_human_full"]))
            .replace("{ref_human_no_ebv}", os.path.join(config["ref_dir"], config["ref_human_no_ebv"]))
            .replace("{ref_vir_cont}", os.path.join(config["ref_dir"], config.get("ref_vir_cont", config.get("ref_viral", "HumanViral_Reference_02-07-2022_SnapGene_plasmids_modified_mm39_ms_modified.fa"))))
            .replace("{viral_rename_map_path}", os.path.join(config["ref_dir"], config.get("viral_rename_map_file", "HumanViral_Reference_02-07-2022_modified.renamed_map.tsv")))
            .replace("{viral_bed_path}", os.path.join(config["ref_dir"], config["viral_bed_file"]))
            .replace("{taxonomy_index_path}", os.path.join(config["ref_dir"], config.get("taxonomy_index_file", "HumanViral_Reference_02-07-2022_taxonomy_index.tsv")))
            .replace("{sample_metadata_path}", os.path.join(config["ref_dir"], config["sample_metadata_file"]))
            .replace("{sample_id_column}", str(config.get("reporting_sample_id_column", config.get("sample_id_column", "sample"))))
            .replace("{phase_column}", str(config.get("reporting_phase_column", config.get("phase_column", "phase"))))
            .replace("{project_column}", str(config.get("reporting_project_column", config.get("project_column", "project"))))
            .replace("{bwa_bin}", str(config["bwa_bin"]))
            .replace("{python_bin}", str(config.get("python_bin", "python3")))
            .replace("{report_script_path}", os.path.join(config["scripts_dir"], config.get("report_script", "generate_report.py")))
            .replace("{combined_refs_dir_path}", os.path.normpath(os.path.join(config["ref_dir"], config.get("combined_refs_dir", ""))))
            .replace("{vironator_out_dirname}", str(config["vironator_out_dirname"]))
            .replace("{reports_out_dirname}", str(config["reports_out_dirname"]))
            .replace("{vironator_jobexec_dirname}", str(config["vironator_jobexec_dirname"]))
            .replace("{reporting_jobexec_dirname}", str(config.get("reporting_jobexec_dirname", "jobexec_reporting")))
            .replace("{enable_spatial_coverage_metrics}", str(config.get("enable_spatial_coverage_metrics", "on")))
            .replace("{coverage_nbins}", str(config.get("coverage_nbins", 10)))
            .replace("{min_genome_length_for_binning}", str(config.get("min_genome_length_for_binning", 1000)))
            .replace("{coverage_breadth_bin_threshold}", str(config.get("coverage_breadth_bin_threshold", 0.10)))
            .replace("{coverage_flat_bin_threshold}", str(config.get("coverage_flat_bin_threshold", 10.0)))
            .replace("{machine_type}", str(config.get("machine_type", "n2-standard-16")))
        )
        
        with open(output.job, "w") as f:
            f.write(formatted_content)


rule make_taxonomy_index:
    """
    Stage 1: Builds 14-column viral taxonomy lookup index TSV from database FASTA.
    """
    input:
        script="scripts/make_taxonomy_index.py",
        config_file="config/ssc_config.yaml"
    output:
        tax_index=os.path.join("config/db_metadata", f"{config.get('db_name', 'HumanViral_Reference_02-07-2022')}_taxonomy_index.tsv")
    run:
        import os, subprocess
        db_file = config.get("viral_database_file", "HumanViral_Reference_02-07-2022_modified.renamed.fa")
        ref_dir = config.get("ref_dir", "/mnt/disks/staff/refs")
        output_bucket = config.get("output_bucket", "")

        local_db_fasta = os.path.join(ref_dir, db_file)
        if not os.path.exists(local_db_fasta):
            if os.path.exists(db_file):
                local_db_fasta = db_file
            elif output_bucket:
                gcs_fa = f"gs://{output_bucket}/refs/{db_file}"
                print(f"[INFO] Reference FASTA not found locally, fetching from {gcs_fa} via gsutil...")
                subprocess.run(f"gsutil -q cp \"{gcs_fa}\" .", shell=True)
                if os.path.exists(db_file):
                    local_db_fasta = db_file

        taxdump_dir = config.get("ncbi_taxdump_dir", os.path.join(ref_dir, "ncbi_taxdump"))
        if not os.path.exists(taxdump_dir):
            taxdump_dir = "ncbi_taxdump"

        os.makedirs("config/db_metadata", exist_ok=True)
        cmd = f"python3 {input.script} --db-fasta \"{local_db_fasta}\" --taxdump-dir \"{taxdump_dir}\" --output \"{output.tax_index}\""
        subprocess.run(cmd, shell=True, check=True)

        if output_bucket:
            gcs_dest = f"gs://{output_bucket}/refs/{os.path.basename(output.tax_index)}"
            print(f"[INFO] Uploading generated taxonomy index to GCS staff bucket: {gcs_dest}")
            subprocess.run(f"gsutil -q cp \"{output.tax_index}\" \"{gcs_dest}\" 2>/dev/null || true", shell=True)

        if os.path.exists(ref_dir) and os.access(ref_dir, os.W_OK):
            target_ref = os.path.join(ref_dir, os.path.basename(output.tax_index))
            subprocess.run(f"cp \"{output.tax_index}\" \"{target_ref}\" 2>/dev/null || true", shell=True)

def get_master_report_path(config, override_key=None):
    ds = config.get("dataset", "DATASET")
    gb = config.get("genome_build", "hg38")
    raw_name = config.get(override_key, "") if override_key else ""
    if not raw_name:
        raw_name = config.get("master_report_file", "{dataset}_{genome_build}_master_report.tsv")
    report_name = str(raw_name).format(dataset=ds, genome_build=gb)

    if os.path.isabs(report_name) and os.path.exists(report_name):
        return report_name

    reports_dir_name = config.get("reports_out_dirname", f"{ds}_{gb}_reports").format(dataset=ds, genome_build=gb)
    stats_dir_name = config.get("stats_out_dirname", f"{ds}_{gb}_stats").format(dataset=ds, genome_build=gb)
    
    # Candidate paths to check in priority order:
    # 1. Local execution work_dir ({report_name})
    # 2. Output dir reports folder (/mnt/disks/staff/{ds}_{gb}_reports/{report_name})
    # 3. Output dir stats folder (/mnt/disks/staff/{ds}_{gb}_stats/{report_name})
    # 4. Output dir refs folder (/mnt/disks/staff/refs/{report_name})
    # 5. Local execution refs folder (./refs/{report_name})
    candidate_paths = [
        os.path.join(config.get("work_dir", "."), report_name),
        os.path.join(config["output_dir"], reports_dir_name, report_name),
        os.path.join(config["output_dir"], stats_dir_name, report_name),
        os.path.join(config.get("ref_dir", "/mnt/disks/staff/refs"), report_name),
        os.path.join(config.get("work_dir", "."), "refs", report_name)
    ]
    
    for p in candidate_paths:
        if os.path.exists(p):
            return p
            
    return os.path.join(config["output_dir"], reports_dir_name, report_name)

rule download_ncbi_refseq:
    """
    Stage 2: Downloads complete RefSeq genomes from NCBI for detected viral species/genus groups.
    """
    input:
        script="scripts/download_ncbi_refseq.py",
        master_report=lambda wildcards: get_master_report_path(config),
        tax_index=config.get("taxonomy_index_file", "config/db_metadata/viral_reference_taxonomy_index.tsv")
    output:
        token="config/ncbi_download.completed"
    run:
        import subprocess
        dl_dir = config.get("ncbi_download_dir", "/mnt/disks/staff/refs/ncbi_download")
        ref_out = os.path.join(config["output_dir"], config["refinement_out_dirname"])
        log_dir = os.path.join(ref_out, "logs")
        rank = config.get("ncbi_download_rank", "species")
        cmd = f"python3 {input.script} --master-report \"{input.master_report}\" --taxonomy-index \"{input.tax_index}\" --download-dir \"{dl_dir}\" --log-dir \"{log_dir}\" --download-rank \"{rank}\""
        subprocess.run(cmd, shell=True, check=True)
        with open(output.token, "w") as f:
            f.write("NCBI RefSeq sequence download stage completed successfully.\n")

rule build_refinement_ref:
    """
    Stage 3: Concatenates Human, Mouse, Plasmids, and downloaded viral FASTAs & builds Bowtie2 index.
    """
    input:
        script="scripts/build_refinement_ref.py",
        download_token="config/ncbi_download.completed"
    output:
        combined_ref=os.path.join(config["ref_dir"], config.get("refinement_combined_ref_file", "combined_human_mouse_plasmids_refinement_viral_2026-08-29.fa"))
    run:
        import subprocess
        ref_human = os.path.join(config["ref_dir"], config["ref_human_full"])
        ref_mouse = os.path.join(config["ref_dir"], config.get("ref_mouse", "mm39_ms_modified.fa"))
        ref_plasmids = os.path.join(config["ref_dir"], config.get("ref_plasmids", "SnapGene_plasmids_modified.fa"))
        dl_dir = config.get("ncbi_download_dir", "/mnt/disks/staff/refs/ncbi_download")
        bt2_build = config.get("bowtie2_build_bin", "bowtie2-build")
        cmd = f"python3 {input.script} --ref-human \"{ref_human}\" --ref-mouse \"{ref_mouse}\" --ref-plasmids \"{ref_plasmids}\" --download-dir \"{dl_dir}\" --output-ref \"{output.combined_ref}\" --bowtie2-build-bin \"{bt2_build}\""
        subprocess.run(cmd, shell=True, check=True)

rule create_refinement_directory:
    """
    Initializes target refinement output directory on GCS using gsutil.
    """
    input:
        placeholder=config["placeholder_file"],
        config_file="config/ssc_config.yaml"
    output:
        token="config/refinement_dir.created"
    shell:
        """
        TARGET_PATH="gs://{config[output_bucket]}/{config[refinement_out_dirname]}/{phase_part}{project_part}test.txt"
        if ! gsutil -q stat "$TARGET_PATH"; then
            gsutil cp {input.placeholder} "$TARGET_PATH"
        fi
        touch {output.token}
        """

rule generate_refinement_job_file:
    """
    Stage 4: Generates ssc_refinement.job from ssc_refinement.job.template.
    """
    input:
        template="config/ssc_refinement.job.template",
        config_file="config/ssc_config.yaml",
        combined_ref=os.path.join(config["ref_dir"], config.get("refinement_combined_ref_file", "combined_human_mouse_plasmids_refinement_viral_2026-08-29.fa"))
    output:
        job="config/ssc_refinement.job"
    run:
        import shutil, subprocess
        staff_scripts = os.path.join(config["output_dir"], "scripts")
        try:
            os.makedirs(staff_scripts, exist_ok=True)
            if os.path.exists("scripts"):
                shutil.copytree("scripts", staff_scripts, dirs_exist_ok=True)
        except Exception:
            bucket = config.get("output_bucket")
            if bucket:
                subprocess.run(f"gsutil -q cp -r scripts/* gs://{bucket}/scripts/ 2>/dev/null", shell=True)

        with open(input.template, "r") as f:
            content = f.read()
        
        formatted_content = (
            content.replace("{dataset}", str(config.get("dataset", "DATASET")))
            .replace("{phase}", str(config["phase"]))
            .replace("{project}", str(config["project"]))
            .replace("{output_bucket}", str(config["output_bucket"]))
            .replace("{output_dir}", str(config["output_dir"]))
            .replace("{refinement_combined_ref_path}", os.path.join(config["ref_dir"], config.get("refinement_combined_ref_file", "combined_human_mouse_plasmids_refinement_viral_2026-08-29.fa")))
            .replace("{taxonomy_index_path}", os.path.join(config["ref_dir"], config.get("taxonomy_index_file", f"{config.get('db_name', 'HumanViral_Reference_02-07-2022')}_taxonomy_index.tsv")))
            .replace("{python_bin}", str(config.get("python_bin", "python3")))
            .replace("{bowtie2_bin}", str(config.get("bowtie2_bin", "bowtie2")))
            .replace("{refinement_script_path}", os.path.join(config["scripts_dir"], config.get("refinement_script", "run_refinement_alignment.py")))
            .replace("{bowtie2_max_multimaps}", str(config.get("bowtie2_max_multimaps", 10)))
            .replace("{refinement_strategy}", str(config.get("refinement_strategy", "clean")))
            .replace("{vironator_out_dirname}", str(config["vironator_out_dirname"]))
            .replace("{refinement_out_dirname}", str(config.get("refinement_out_dirname", "DATASET_refinement")))
            .replace("{vironator_jobexec_dirname}", str(config["vironator_jobexec_dirname"]))
            .replace("{refinement_jobexec_dirname}", str(config.get("refinement_jobexec_dirname", "jobexec_refinement")))
            .replace("{machine_type}", str(config.get("machine_type", "n2-standard-16")))
        )
        
        with open(output.job, "w") as f:
            f.write(formatted_content)

rule merge_refinement_reports:
    """
    Consolidates individual per-sample refined reports into master cohort report.
    """
    input:
        script="scripts/merge_refinement_reports.py",
        config_file="config/ssc_config.yaml"
    output:
        master_report="cohort_refinement_master.tsv"
    run:
        import subprocess
        ref_dir = os.path.join(config["output_dir"], config.get("refinement_out_dirname", "DATASET_refinement"))
        cmd = f"python3 {input.script} --refinement-dir \"{ref_dir}\" --out-file \"{output.master_report}\""
        subprocess.run(cmd, shell=True, check=True)

rule generate_coverage_job_file:
    """
    Generates ssc_coverage.job from ssc_coverage.job.template.
    """
    input:
        template="config/ssc_coverage.job.template",
        config_file="config/ssc_config.yaml"
    output:
        job="config/ssc_coverage.job"
    run:
        with open(input.template, "r") as f:
            content = f.read()
        
        formatted_content = (
            content.replace("{dataset}", str(config.get("dataset", "DATASET")))
            .replace("{phase}", str(config["phase"]))
            .replace("{project}", str(config["project"]))
            .replace("{data_bucket}", str(config["data_bucket"]))
            .replace("{output_bucket}", str(config["output_bucket"]))
            .replace("{output_dir}", str(config["output_dir"]))
            .replace("{data_dir}", str(config["data_dir"]))
            .replace("{data_subdir}", str(config.get("data_subdir", "")))
            .replace("{input_keyword}", str(config.get("input_keyword", "final")))
            .replace("{input_suffix}", str(config.get("input_suffix", "cram")))
            .replace("{coverage_out_dirname}", str(config.get("coverage_out_dirname", "DATASET_coverage")))
            .replace("{coverage_jobexec_dirname}", str(config.get("coverage_jobexec_dirname", "jobexec_coverage")))
            .replace("{raw_metadata_path}", os.path.join(config["ref_dir"], config.get("raw_metadata_file", "")) if config.get("raw_metadata_file") else "")
            .replace("{metadata_separator}", str(config.get("metadata_separator", "tab")).lower())
            .replace("{sample_id_column}", str(config.get("sample_id_column", "sample")))
            .replace("{phase_column}", str(config.get("phase_column", "phase")))
            .replace("{project_column}", str(config.get("project_column", "project")))
            .replace("{machine_type}", str(config.get("machine_type", "n2-standard-16")))
        )
        
        with open(output.job, "w") as f:
            f.write(formatted_content)

rule generate_stats:
    """
    Generates {dataset}_{genome_build}_stats_summary.tsv and {dataset}_{genome_build}_stats_summary.md locally and copies to GCS bucket via gsutil.
    """
    input:
        script="scripts/generate_stats.py" if os.path.exists("scripts/generate_stats.py") else os.path.join(config["scripts_dir"], config.get("stats_script", "generate_stats.py")),
        master_report=lambda wildcards: get_master_report_path(config),
        config_file="config/ssc_config.yaml"
    output:
        tsv=f"{config.get('dataset', 'DATASET')}_{config.get('genome_build', 'hg38')}_stats_summary.tsv",
        md=f"{config.get('dataset', 'DATASET')}_{config.get('genome_build', 'hg38')}_stats_summary.md"
    run:
        import subprocess
        ds = config.get("dataset", "DATASET")
        gb = config.get("genome_build", "hg38")
        out_dir = "."
        
        phase = str(config.get("stats_target_phase", config.get("phase", "")))
        project = str(config.get("stats_target_project", config.get("project", "")))
        target_strat = str(config.get("stats_target_strategy", "exogeneSR_viral_clean_filtered.sorted.flags.cram"))
        strategies = target_strat
        cohort_scope = str(config.get("stats_cohort_scope", config.get("cohort_scope", "both")))
        short_names = str(config.get("viral_short_names_file", "HumanViral_Reference_02-07-2022_modified.renamed_map_short.tsv"))
        filter_labels = str(config.get("stats_filter_labels_file", config.get("sample_label_filter_file", "")))
        gen_filt = str(config.get("stats_generate_filtered_set", "off")).lower()

        # Subsection switches
        sw_summary = str(config.get("enable_summary_tables", "on")).lower()
        sw_tax = str(config.get("enable_taxonomy_plots", "on")).lower()
        sw_tax_broken = str(config.get("enable_broken_axis_taxonomy", "on")).lower()
        sw_family = str(config.get("enable_family_background_overlay", "on")).lower()
        sw_enrich = str(config.get("sample_enrichment_plots", "on")).lower()
        sw_demo = str(config.get("enable_demographics_plots", "on")).lower()
        sw_abund = str(config.get("enable_abundance_distributions", "on")).lower()
        sw_multi_dens = str(config.get("enable_multi_virus_density_plot", "on")).lower()
        dens_top_n = int(config.get("multi_density_top_n_viruses", 15))
        dens_scale = str(config.get("multi_density_x_scale", "log")).lower()
        reads_pa = str(config.get("reads_panel_a_loglog", "on"))
        reads_pb = str(config.get("reads_panel_b_log_y", "on"))
        cn_pa = str(config.get("copy_number_panel_a_loglog", "on"))
        cn_pb = str(config.get("copy_number_panel_b_log_y", "on"))
        cutoff = int(config.get("log_scale_read_cutoff", 30))
        cn_cutoff = float(config.get("log_scale_copy_number_cutoff", 0.1))
        prev_cutoff = float(config.get("prelim_prevalence_cutoff_pct", 5.0))
        mean_cutoff = float(config.get("prelim_mean_read_cutoff", 6.0))

        sw_hm = str(config.get("enable_heatmaps", "on")).lower()
        rc_switch = str(config.get("heatmap_read_counts", "off")).lower()
        cn_switch = str(config.get("heatmap_copy_number", "off")).lower()
        hm_min_reads = int(config.get("heatmap_min_reads_cutoff", 3))
        hm_stratify = str(config.get("heatmap_stratify_by", ""))
        hm_exclude = " ".join([f'"{x}"' for x in config.get("heatmap_exclude_viruses", [])])

        sw_entropy = str(config.get("enable_spatial_entropy_plots", "on")).lower()
        sw_cov = str(config.get("enable_coverage_qc_plots", "on")).lower()
        peak_fold = float(config.get("coverage_artifact_peak_fold_threshold", 5.0))
        min_recur = int(config.get("coverage_artifact_min_sample_recurrence", 3))
        group_lvl = str(config.get("stats_taxonomic_group_level", "species")).lower()

        stats_dir_name = config.get("stats_out_dirname", f"{ds}_{gb}_stats")
        plots_dir_name = config.get("plots_out_dirname", f"{ds}_{gb}_plots")

        cmd = (
            f"python3 {input.script} --input-report \"{input.master_report}\" --out-dir \"{out_dir}\" "
            f"--dataset \"{ds}\" --genome-build \"{gb}\" --target-phase \"{phase}\" --target-project \"{project}\" "
            f"--strategies {strategies} --cohort-scope \"{cohort_scope}\" "
            f"--viral-short-names-file \"{short_names}\" --stats-filter-labels-file \"{filter_labels}\" "
            f"--stats-generate-filtered-set \"{gen_filt}\" --enable-summary-tables \"{sw_summary}\" "
            f"--enable-taxonomy-plots \"{sw_tax}\" --enable-broken-axis-taxonomy \"{sw_tax_broken}\" "
            f"--enable-family-background-overlay \"{sw_family}\" --sample-enrichment-plots \"{sw_enrich}\" "
            f"--enable-demographics-plots \"{sw_demo}\" --enable-abundance-distributions \"{sw_abund}\" "
            f"--enable-multi-virus-density-plot \"{sw_multi_dens}\" --multi-density-top-n-viruses {dens_top_n} "
            f"--multi-density-x-scale \"{dens_scale}\" --reads-panel-a-loglog \"{reads_pa}\" "
            f"--reads-panel-b-log-y \"{reads_pb}\" --copy-number-panel-a-loglog \"{cn_pa}\" "
            f"--copy-number-panel-b-log-y \"{cn_pb}\" --log-scale-read-cutoff {cutoff} "
            f"--log-scale-copy-number-cutoff {cn_cutoff} --prelim-prevalence-cutoff-pct {prev_cutoff} "
            f"--prelim-mean-read-cutoff {mean_cutoff} --enable-heatmaps \"{sw_hm}\" "
            f"--heatmap-read-counts \"{rc_switch}\" --heatmap-copy-number \"{cn_switch}\" "
            f"--heatmap-min-reads-cutoff {hm_min_reads} --heatmap-stratify-by \"{hm_stratify}\" "
            f"--enable-spatial-entropy-plots \"{sw_entropy}\" --enable-coverage-qc-plots \"{sw_cov}\" "
            f"--coverage-artifact-peak-fold-threshold {peak_fold} --coverage-artifact-min-sample-recurrence {min_recur} "
            f"--group-level \"{group_lvl}\" --plots-dir \"{plots_dir_name}\" --stats-dir \"{stats_dir_name}\""
        )
        if hm_exclude:
            cmd += f" --heatmap-exclude-viruses {hm_exclude}"
        subprocess.run(cmd, shell=True, check=True)

        # Copy local outputs to GCS bucket if output_bucket is configured
        output_bucket = config.get("output_bucket", "")
        if output_bucket:
            gcs_dest = f"gs://{output_bucket}/{stats_out_dirname}/"
            subprocess.run(f"gsutil -q cp -r {stats_out_dirname}/* {gcs_dest} 2>/dev/null || true", shell=True)
            gcs_plots = f"gs://{output_bucket}/{plots_out_dirname}/"
            subprocess.run(f"gsutil -q cp -r {plots_out_dirname}/* {gcs_plots} 2>/dev/null || true", shell=True)
            if os.path.exists("/mnt/disks/staff"):
                subprocess.run(f"cp -r {stats_out_dirname}/* /mnt/disks/staff/{stats_out_dirname}/ 2>/dev/null || true", shell=True)
                subprocess.run(f"cp -r {plots_out_dirname}/* /mnt/disks/staff/{plots_out_dirname}/ 2>/dev/null || true", shell=True)

rule create_stats_and_plots_directory:
    """
    Initializes staff bucket output directories for stats and plots using gsutil.
    """
    input:
        placeholder=config["placeholder_file"],
        config_file="config/ssc_config.yaml"
    output:
        token="config/stats_dir.created"
    shell:
        """
        PLOTS_PATH="gs://{config[output_bucket]}/{config[plots_out_dirname]}/test.txt"
        STATS_PATH="gs://{config[output_bucket]}/{config[stats_out_dirname]}/test.txt"
        gsutil cp {input.placeholder} "$PLOTS_PATH" 2>/dev/null || true
        gsutil cp {input.placeholder} "$STATS_PATH" 2>/dev/null || true
        touch {output.token}
        """

rule generate_distributions:
    """
    Generates high-resolution TIFF distribution plots and virus_stats_summary TSV in flat staff bucket folders.
    """
    input:
        dir_created="config/stats_dir.created",
        script="scripts/generate_distributions.py" if os.path.exists("scripts/generate_distributions.py") else os.path.join(config["scripts_dir"], config.get("distributions_script", "generate_distributions.py")),
        master_report=lambda wildcards: get_master_report_path(config),
        config_file="config/ssc_config.yaml"
    output:
        token="config/distributions.done"
    params:
        ds=lambda wildcards: str(config.get("dataset", "DATASET")),
        gb=lambda wildcards: str(config.get("genome_build", config.get("build", "hg38"))),
        phase=lambda wildcards: str(config.get("phase", "")),
        project=lambda wildcards: str(config.get("project", "")),
        plots_dir=lambda wildcards: os.path.join(
            config["output_dir"],
            config.get("plots_out_dirname", "DATASET_plots")
        ),
        stats_dir=lambda wildcards: os.path.join(
            config["output_dir"],
            config.get("stats_out_dirname", "DATASET_stats")
        ),
        strategies=lambda wildcards: " ".join(config.get("target_strategies", ["exogeneSR_viral_clean_filtered.sorted.flags.cram"])),
        cohort_scope=lambda wildcards: str(config.get("cohort_scope", "combined_all")),
        panel_a_loglog=lambda wildcards: str(config.get("panel_a_loglog", "on")),
        panel_b_log_y=lambda wildcards: str(config.get("panel_b_log_y", "on")),
        min_total_reads=lambda wildcards: int(config.get("min_total_reads_to_plot", 3)),
        min_max_reads=lambda wildcards: int(config.get("min_max_reads_to_plot", 3)),
        log_scale_cutoff=lambda wildcards: int(config.get("log_scale_read_cutoff", 30)),
        prelim_prev_cutoff=lambda wildcards: float(config.get("prelim_prevalence_cutoff_pct", 5.0)),
        prelim_mean_cutoff=lambda wildcards: float(config.get("prelim_mean_read_cutoff", 6.0))
    shell:
        """
        PLOTS_GCS="gs://{config[output_bucket]}/{config[plots_out_dirname]}/test.txt"
        STATS_GCS="gs://{config[output_bucket]}/{config[stats_out_dirname]}/test.txt"
        python3 {input.script} --input-report {input.master_report} --plots-dir "{params.plots_dir}" --stats-dir "{params.stats_dir}" --dataset "{params.ds}" --genome-build "{params.gb}" --target-phase "{params.phase}" --target-project "{params.project}" --strategies {params.strategies} --cohort-scope "{params.cohort_scope}" --panel-a-loglog "{params.panel_a_loglog}" --panel-b-log-y "{params.panel_b_log_y}" --min-total-reads-to-plot {params.min_total_reads} --min-max-reads-to-plot {params.min_max_reads} --log-scale-read-cutoff {params.log_scale_cutoff} --prelim-prevalence-cutoff-pct {params.prelim_prev_cutoff} --prelim-mean-read-cutoff {params.prelim_mean_cutoff}
        touch {output.token}
        """

rule generate_flag_difference_crams:
    """
    Generates difference CRAM files (exogeneSR_viral_clean_filtered.sorted.flags.additional.cram),
    full flags vs. noflags comparison mini-reports, and automated IGV PNG snapshots for non-zero difference pairs.
    """
    input:
        script="scripts/generate_flag_difference_crams.py" if os.path.exists("scripts/generate_flag_difference_crams.py") else os.path.join(config["scripts_dir"], config.get("flag_difference_script", "generate_flag_difference_crams.py")),
        master_report=lambda wildcards: get_master_report_path(config),
        config_file="config/ssc_config.yaml"
    output:
        token="config/flag_difference_crams.done"
    params:
        ds=lambda wildcards: str(config.get("dataset", "MCBiobank")),
        gb=lambda wildcards: str(config.get("genome_build", "hg38")),
        phase=lambda wildcards: str(config.get("phase", "")),
        project=lambda wildcards: str(config.get("project", "")),
        bucket=lambda wildcards: str(config.get("output_bucket", "")),
        custom_provided=lambda wildcards: str(config.get("custom_input_tsv_provided", "no")).lower(),
        custom_path=lambda wildcards: str(config.get("custom_input_tsv_path", "")),
        out_dir=lambda wildcards: str(config.get("output_dir", "/mnt/disks/staff")),
        vironator_dir=lambda wildcards: str(config.get("vironator_out_dirname", f"{config.get('dataset', 'MCBiobank')}_{config.get('genome_build', 'hg38')}_vironator")),
        comp_dir=lambda wildcards: str(config.get("comparison_out_dirname", f"{config.get('dataset', 'MCBiobank')}_{config.get('genome_build', 'hg38')}_comparisons")),
        cram_noflags=lambda wildcards: str(config.get("cram_noflags_file", "exogeneSR_viral_clean_filtered.sorted.cram")),
        cram_flags=lambda wildcards: str(config.get("cram_flags_file", "exogeneSR_viral_clean_filtered.sorted.flags.cram")),
        cram_add=lambda wildcards: str(config.get("cram_additional_file", "exogeneSR_viral_clean_filtered.sorted.flags.additional.cram"))
    shell:
        """
        if [ "{params.custom_provided}" = "yes" ] && [ -n "{params.custom_path}" ]; then
            python3 {input.script} --input-tsv "{params.custom_path}" --cram-noflags "{params.cram_noflags}" --cram-flags "{params.cram_flags}" --cram-additional "{params.cram_add}" --output-dir "{params.out_dir}" --vironator-dirname "{params.vironator_dir}" --stats-dirname "{params.comp_dir}" --dataset "{params.ds}" --genome-build "{params.gb}" --phase "{params.phase}" --project "{params.project}" --output-bucket "{params.bucket}"
        else
            python3 {input.script} --master-report "{input.master_report}" --cram-noflags "{params.cram_noflags}" --cram-flags "{params.cram_flags}" --cram-additional "{params.cram_add}" --output-dir "{params.out_dir}" --vironator-dirname "{params.vironator_dir}" --stats-dirname "{params.comp_dir}" --dataset "{params.ds}" --genome-build "{params.gb}" --phase "{params.phase}" --project "{params.project}" --output-bucket "{params.bucket}"
        fi
        
        # Sync generated comparison TSV reports to output bucket if configured
        if [ -n "{config[output_bucket]}" ]; then
            GCS_DEST="gs://{config[output_bucket]}/{params.comp_dir}/"
            if [ -d "{params.comp_dir}" ]; then
                gsutil -q cp {params.comp_dir}/* "$GCS_DEST" 2>/dev/null || true
            fi
            if [ -d "{params.out_dir}/{params.comp_dir}" ]; then
                gsutil -q cp {params.out_dir}/{params.comp_dir}/* "$GCS_DEST" 2>/dev/null || true
            fi
            rm -rf "./{params.comp_dir}" 2>/dev/null || true
        fi
        touch {output.token}
        """

rule create_breakpoints_directory:
    """
    Initializes the target breakpoints output directory on GCS using gsutil if not already initialized.
    """
    input:
        placeholder=config["placeholder_file"],
        config_file="config/ssc_config.yaml"
    output:
        token="config/breakpoints_dir.created"
    shell:
        """
        TARGET_PATH="gs://{config[output_bucket]}/{config[discordant_out_dirname]}/test.txt"
        if ! gsutil -q stat "$TARGET_PATH"; then
            gsutil cp {input.placeholder} "$TARGET_PATH"
        fi
        touch {output.token}
        """

rule generate_discordant_job_file:
    """
    Module 10: Filters the merged final viral report TSV using YAML thresholds
    (discordant_min_viral_reads, discordant_min_evenness_j) to generate a filtered
    sample list and generates ssc_discordant.job from ssc_discordant.job.template.
    """
    input:
        template="config/ssc_discordant.job.template",
        config_file="config/ssc_config.yaml",
        script="scripts/extract_discordant_integrations.py",
        filter_script="scripts/filter_discordant_targets.py"
    output:
        job="config/ssc_discordant.job",
        filtered_samples=str(config.get("discordant_filtered_samples_list", "config/samples_{dataset}_discordant_filtered.txt")).format(
            dataset=config.get("dataset", "DATASET"),
            genome_build=config.get("genome_build", "hg38"),
        )
    run:
        import shutil, subprocess
        ds = config.get("dataset", "DATASET")
        gb = config.get("genome_build", "hg38")
        reports_dirname = str(config.get("reports_out_dirname", f"{ds}_{gb}_reports")).format(dataset=ds, genome_build=gb)
        stats_dirname = str(config.get("stats_out_dirname", f"{ds}_{gb}_stats")).format(dataset=ds, genome_build=gb)
        raw_report_name = str(config.get("discordant_master_report", config.get("master_report_file", "{dataset}_{genome_build}_master_report.tsv"))).format(dataset=ds, genome_build=gb)
        report_basename = os.path.basename(raw_report_name)
        resolved_report_path = get_master_report_path(config, override_key="discordant_master_report")
        report_strategy = str(config.get("discordant_report_strategy", "clean_flags"))
        min_viral_reads = int(config.get("discordant_min_viral_reads", 6))
        min_evenness_j = float(config.get("discordant_min_evenness_j", 0.2))
        filtered_samples_out = output.filtered_samples
        filtered_hits_out = f"config/{ds}_discordant_target_hits.tsv"

        staff_scripts = os.path.join(config["output_dir"], "scripts")
        staff_metadata = os.path.join(config["output_dir"], "db_metadata")
        bucket = config.get("output_bucket", "")
        try:
            os.makedirs(staff_scripts, exist_ok=True)
            os.makedirs(staff_metadata, exist_ok=True)
            if os.path.exists("scripts"):
                shutil.copytree("scripts", staff_scripts, dirs_exist_ok=True)
        except Exception:
            if bucket:
                subprocess.run(f"gsutil -q cp -r scripts/* gs://{bucket}/scripts/ 2>/dev/null || true", shell=True)

        # If merged final report TSV is not found locally on head node, auto-fetch from GCS bucket
        if not os.path.exists(resolved_report_path) and bucket:
            local_cache = os.path.join("config", report_basename)
            gcs_candidates = [
                f"gs://{bucket}/{reports_dirname}/{report_basename}",
                f"gs://{bucket}/{stats_dirname}/{report_basename}",
                f"gs://{bucket}/refs/{report_basename}",
                f"gs://{bucket}/db_metadata/{report_basename}",
            ]
            for gcs_uri in gcs_candidates:
                res = subprocess.run(f"gsutil -q cp \"{gcs_uri}\" \"{local_cache}\" 2>/dev/null", shell=True)
                if res.returncode == 0 and os.path.exists(local_cache):
                    print(f"[INFO] Downloaded merged final report TSV from GCS: {gcs_uri} -> {local_cache}")
                    resolved_report_path = local_cache
                    break

        # Generate filtered sample list & sync report to staff disk/GCS
        worker_report_path = os.path.join(config["output_dir"], reports_dirname, report_basename)
        if os.path.exists(resolved_report_path):
            subprocess.run(
                [
                    "python3", input.filter_script,
                    "--master-report", resolved_report_path,
                    "--report-strategy", report_strategy,
                    "--min-viral-reads", str(min_viral_reads),
                    "--min-evenness-j", str(min_evenness_j),
                    "--out-samples", filtered_samples_out,
                    "--out-hits", filtered_hits_out,
                ],
                check=True,
            )
            # Ensure worker nodes can access the merged report via /mnt/disks/staff/db_metadata/
            try:
                shutil.copy2(resolved_report_path, os.path.join(staff_metadata, report_basename))
                shutil.copy2(filtered_hits_out, os.path.join(staff_metadata, os.path.basename(filtered_hits_out)))
            except Exception:
                if bucket:
                    subprocess.run(f"gsutil -q cp \"{resolved_report_path}\" gs://{bucket}/db_metadata/{report_basename} 2>/dev/null || true", shell=True)
                    subprocess.run(f"gsutil -q cp \"{filtered_hits_out}\" gs://{bucket}/db_metadata/{os.path.basename(filtered_hits_out)} 2>/dev/null || true", shell=True)
            if resolved_report_path.startswith(config["output_dir"]):
                worker_report_path = resolved_report_path
            else:
                worker_report_path = os.path.join(config["output_dir"], "db_metadata", report_basename)
        else:
            raise FileNotFoundError(
                f"Merged final report TSV '{report_basename}' was not found locally or in GCS "
                f"(checked local work_dir, gs://{bucket}/{reports_dirname}/, gs://{bucket}/{stats_dirname}/, gs://{bucket}/refs/). "
                f"Set 'discordant_master_report' in config/ssc_config.yaml to the exact path or filename."
            )

        with open(input.template, "r") as f:
            content = f.read()

        formatted_content = (
            content.replace("{dataset}", str(ds))
            .replace("{phase}", str(config["phase"]))
            .replace("{project}", str(config["project"]))
            .replace("{output_bucket}", str(config["output_bucket"]))
            .replace("{output_dir}", str(config["output_dir"]))
            .replace("{ref_human_no_ebv}", os.path.join(config["ref_dir"], config["ref_human_no_ebv"]))
            .replace("{ref_vir_cont}", os.path.join(config["ref_dir"], config.get("ref_vir_cont", config.get("ref_viral", "HumanViral_Reference_02-07-2022_SnapGene_plasmids_modified_mm39_ms_modified.fa"))))
            .replace("{combined_refs_dir_path}", os.path.normpath(os.path.join(config["ref_dir"], config.get("combined_refs_dir", ""))))
            .replace("{human_contigs_path}", os.path.join(config["ref_dir"], config.get("human_contigs_file", "GRCh38_full_analysis_set_plus_decoy_hla_modified.renamed.contigs.txt")))
            .replace("{viral_contigs_path}", os.path.join(config["ref_dir"], config.get("viral_contigs_file", "HumanViral_Reference_02-07-2022_modified.renamed.contigs.txt")))
            .replace("{viral_rename_map_path}", os.path.join(config["ref_dir"], config.get("viral_rename_map_file", f"{config.get('db_name', 'HumanViral_Reference_02-07-2022')}_map.tsv")))
            .replace("{human_gene_annotation_path}", os.path.join(config["ref_dir"], config.get("human_gene_annotation_file", "gencode.v38.annotation.genes.bed")))
            .replace("{python_bin}", str(config.get("python_bin", "python3")))
            .replace("{samtools_bin}", str(config.get("samtools_bin", "samtools")))
            .replace("{discordant_script_path}", os.path.join(config["scripts_dir"], config.get("discordant_script", "extract_discordant_integrations.py")))
            .replace("{discordant_input_strategy}", str(config.get("discordant_input_strategy", "exogeneSR_viral_clean.cram")))
            .replace("{discordant_master_report_name}", report_basename)
            .replace("{discordant_master_report_path}", worker_report_path)
            .replace("{discordant_report_strategy}", report_strategy)
            .replace("{discordant_min_viral_reads}", str(min_viral_reads))
            .replace("{discordant_min_evenness_j}", str(min_evenness_j))
            .replace("{vironator_out_dirname}", str(config["vironator_out_dirname"]))
            .replace("{reports_out_dirname}", reports_dirname)
            .replace("{stats_out_dirname}", stats_dirname)
            .replace("{breakpoints_out_dirname}", str(config.get("discordant_out_dirname", f"{ds}_{gb}_integration")).format(dataset=ds, genome_build=gb))
            .replace("{vironator_jobexec_dirname}", str(config["vironator_jobexec_dirname"]))
            .replace("{discordant_jobexec_dirname}", str(config.get("discordant_jobexec_dirname", f"jobexec_{ds}_{gb}_integration")).format(dataset=ds, genome_build=gb))
            .replace("{discordant_clean_outdir}", str(config.get("discordant_clean_outdir", "on")))
            .replace("{machine_type}", str(config.get("machine_type", "n2-standard-16")))
            .replace("{discordant_min_mapq}", str(config.get("discordant_min_mapq", 20)))
            .replace("{discordant_min_aligned_len}", str(config.get("discordant_min_aligned_len", 35)))
            .replace("{softclip_min_primary_mapq}", str(config.get("softclip_min_primary_mapq", 10)))
            .replace("{softclip_min_sa_mapq}", str(config.get("softclip_min_sa_mapq", 10)))
            .replace("{softclip_min_clip_len}", str(config.get("softclip_min_clip_len", 25)))
            .replace("{integration_cluster_window}", str(config.get("integration_cluster_window", 500)))
            .replace("{integration_min_support_reads}", str(config.get("integration_min_support_reads", 2)))
            .replace("{confidence_high_min_split}", str(config.get("confidence_high_min_split", 1)))
            .replace("{confidence_high_min_total}", str(config.get("confidence_high_min_total", 3)))
            .replace("{confidence_medium_min_discordant}", str(config.get("confidence_medium_min_discordant", 3)))
            .replace("{plot_integration_plots}", str(config.get("plot_integration_plots", "on")))
            .replace("{plot_min_support_reads}", str(config.get("plot_min_support_reads", 3)))
            .replace("{plot_top_loci_count}", str(config.get("plot_top_loci_count", 5)))
        )

        with open(output.job, "w") as f:
            f.write(formatted_content)

rule merge_breakpoint_reports:
    """
    Consolidates individual per-sample integration breakpoint reports into a master cohort report.
    """
    input:
        script="scripts/merge_breakpoint_reports.py",
        config_file="config/ssc_config.yaml"
    output:
        master_report="cohort_breakpoints_master.tsv"
    run:
        import subprocess
        ds = config.get("dataset", "DATASET")
        gb = config.get("genome_build", "hg38")
        integration_dirname = str(config.get("discordant_out_dirname", f"{ds}_{gb}_integration")).format(dataset=ds, genome_build=gb)
        integration_dir = os.path.join(config["output_dir"], integration_dirname)
        cmd = f"python3 {input.script} --integration-dir \"{integration_dir}\" --out-file \"{output.master_report}\""
        subprocess.run(cmd, shell=True, check=True)

rule generate_human_alignment_job_file:
    """
    Module 0: Generates ssc_human_alignment.job from ssc_human_alignment.job.template.
    """
    input:
        template="config/ssc_human_alignment.job.template",
        config_file="config/ssc_config.yaml"
    output:
        job="config/ssc_human_alignment.job"
    run:
        with open(input.template, "r") as f:
            content = f.read()

        ds = str(config.get("dataset", "DATASET"))
        gb = str(config.get("genome_build", "hg38"))
        human_align_out = str(config.get("human_alignment_out_dirname", "{dataset}_{genome_build}_human_alignment")).replace("{dataset}", ds).replace("{genome_build}", gb)
        human_align_jobexec = str(config.get("human_alignment_jobexec_dirname", "jobexec_human_alignment_{dataset}_{genome_build}")).replace("{dataset}", ds).replace("{genome_build}", gb)

        formatted_content = (
            content.replace("{dataset}", ds)
            .replace("{genome_build}", gb)
            .replace("{phase}", str(config.get("phase", "")))
            .replace("{project}", str(config.get("project", "")))
            .replace("{output_bucket}", str(config["output_bucket"]))
            .replace("{machine_type}", str(config.get("machine_type", "n2-standard-64")))
            .replace("{human_alignment_jobexec_dirname}", human_align_jobexec)
            .replace("{bwa_bin}", str(config.get("bwa_bin", "bwa")))
            .replace("{samtools_bin}", str(config.get("samtools_bin", "samtools")))
            .replace("{threads}", str(config.get("threads", 64)))
            .replace("{human_align_ref}", str(config.get("human_align_ref", os.path.join(config.get("ref_dir", "/mnt/disks/staff/refs"), "GRCh38_full_analysis_set_plus_decoy_hla_modified.renamed.fa"))))
            .replace("{data_dir}", str(config.get("data_dir", "/mnt/disks/lab")))
            .replace("{data_subdir}", str(config.get("data_subdir", "")))
            .replace("{fastq_suffix}", str(config.get("fastq_suffix", "fastq.gz")))
            .replace("{fastq_r1_pattern}", str(config.get("fastq_r1_pattern", "{sample}_L001_R1_001.{suffix}")))
            .replace("{fastq_r2_pattern}", str(config.get("fastq_r2_pattern", "{sample}_L001_R2_001.{suffix}")))
            .replace("{output_dir}", str(config.get("output_dir", "/mnt/disks/staff")))
            .replace("{human_alignment_out_dirname}", human_align_out)
        )

        with open(output.job, "w") as f:
            f.write(formatted_content)

rule create_kraken_directory:
    """
    Initializes the target kraken output directory on GCS using gsutil if not already initialized.
    """
    input:
        placeholder=config["placeholder_file"],
        config_file="config/ssc_config.yaml"
    output:
        token="config/kraken_dir.created"
    shell:
        """
        TARGET_PATH="gs://{config[output_bucket]}/{config[kraken_out_dirname]}/{phase_part}{project_part}test.txt"
        if ! gsutil -q stat "$TARGET_PATH"; then
            gsutil cp {input.placeholder} "$TARGET_PATH"
        fi
        touch {output.token}
        """

rule generate_kraken_job_file:
    """
    Module: Generates ssc_kraken.job from ssc_kraken.job.template.
    """
    input:
        template="config/ssc_kraken.job.template",
        config_file="config/ssc_config.yaml"
    output:
        job="config/ssc_kraken.job"
    run:
        with open(input.template, "r") as f:
            content = f.read()

        ds = str(config.get("dataset", "DATASET"))
        gb = str(config.get("genome_build", "hg38"))
        kraken_out = str(config.get("kraken_out_dirname", "{dataset}_{genome_build}_kraken")).replace("{dataset}", ds).replace("{genome_build}", gb)
        kraken_jobexec = str(config.get("kraken_jobexec_dirname", "jobexec_kraken_{dataset}_{genome_build}")).replace("{dataset}", ds).replace("{genome_build}", gb)

        formatted_content = (
            content.replace("{dataset}", ds)
            .replace("{genome_build}", gb)
            .replace("{phase}", str(config.get("phase", "")))
            .replace("{project}", str(config.get("project", "")))
            .replace("{output_bucket}", str(config["output_bucket"]))
            .replace("{machine_type}", str(config.get("machine_type", "n2-standard-64")))
            .replace("{kraken_jobexec_dirname}", kraken_jobexec)
            .replace("{kraken_bin}", str(config.get("kraken_bin", "kraken2")))
            .replace("{threads}", str(config.get("kraken_threads", config.get("threads", 64))))
            .replace("{kraken_db}", str(config.get("kraken_db", os.path.join(config.get("ref_dir", "/mnt/disks/staff/refs"), "kraken2_human_viral_plasmids"))))
            .replace("{data_dir}", str(config.get("data_dir", "/mnt/disks/lab")))
            .replace("{data_subdir}", str(config.get("data_subdir", "")))
            .replace("{fastq_suffix}", str(config.get("kraken_input_suffix", config.get("fastq_suffix", "fastq.gz"))))
            .replace("{fastq_r1_pattern}", str(config.get("kraken_fastq_r1_pattern", config.get("fastq_r1_pattern", "{sample}_L001_R1_001.{suffix}"))))
            .replace("{fastq_r2_pattern}", str(config.get("kraken_fastq_r2_pattern", config.get("fastq_r2_pattern", "{sample}_L001_R2_001.{suffix}"))))
            .replace("{output_dir}", str(config.get("output_dir", "/mnt/disks/staff")))
            .replace("{kraken_out_dirname}", kraken_out)
            .replace("{kraken_confidence}", str(config.get("kraken_confidence", "0.0")))
            .replace("{kraken_quick_mode}", str(config.get("kraken_quick_mode", "off")))
            .replace("{kraken_memory_mapping}", str(config.get("kraken_memory_mapping", "off")))
            .replace("{kraken_save_classified_reads}", str(config.get("kraken_save_classified_reads", "off")))
        )

        with open(output.job, "w") as f:
            f.write(formatted_content)

rule generate_kraken_build_job_file:
    """
    Module 0B: Generates ssc_kraken_build.job from ssc_kraken_build.job.template.
    Configures a single worker VM job to build a custom Kraken2 v2.1.2 database
    with 3000 GB persistent storage on /mnt/disks/staff.
    """
    input:
        template="config/ssc_kraken_build.job.template",
        config_file="config/ssc_config.yaml"
    output:
        job="config/ssc_kraken_build.job"
    run:
        import shutil, subprocess
        staff_scripts = os.path.join(config.get("output_dir", "/mnt/disks/staff"), "scripts")
        staff_metadata = os.path.join(config.get("output_dir", "/mnt/disks/staff"), "db_metadata")
        try:
            os.makedirs(staff_scripts, exist_ok=True)
            os.makedirs(staff_metadata, exist_ok=True)
            if os.path.exists("scripts"):
                shutil.copytree("scripts", staff_scripts, dirs_exist_ok=True)
            if os.path.exists("config/db_metadata"):
                shutil.copytree("config/db_metadata", staff_metadata, dirs_exist_ok=True)
        except Exception:
            bucket = config.get("output_bucket")
            if bucket:
                subprocess.run(f"gsutil -q cp -r scripts/* gs://{bucket}/scripts/ 2>/dev/null || true", shell=True)
                subprocess.run(f"gsutil -q cp -r config/db_metadata/*.* gs://{bucket}/db_metadata/ 2>/dev/null || true", shell=True)

        with open(input.template, "r") as f:
            content = f.read()

        ds = str(config.get("dataset", "DATASET"))

        gb = str(config.get("genome_build", "hg38"))
        kb_jobexec = str(config.get("kraken_build_jobexec_dirname", "jobexec_kraken_build_{dataset}_{genome_build}")).replace("{dataset}", ds).replace("{genome_build}", gb)
        kb_machine = str(config.get("kraken_build_machine_type", config.get("machine_type", "n2-standard-64")))

        formatted_content = (
            content.replace("{output_bucket}", str(config["output_bucket"]))
            .replace("{kraken_build_jobexec_dirname}", kb_jobexec)
            .replace("{machine_type}", kb_machine)
            .replace("{kraken_build_source_fasta}", str(config.get("kraken_build_source_fasta", "gs://ml-phi-staff-m277455-p-rsa-us-central1-p-a3d4/refs/combined_GRCh38_full_analysis_set_plus_decoy_hla_no_ebv_modified.renamed_HumanViral_Reference_02-07-2022_modified_SnapGene_modified_mm39_modified.fa")))
            .replace("{kraken_build_taxonomy_gcs}", str(config.get("kraken_build_taxonomy_gcs", "gs://ml-phi-staff-m277455-p-rsa-us-central1-p-a3d4/refs/kraken_HumanViral_Reference_02-07-2022_modified_SnapGene_modified_mm39_modified/taxonomy")))
            .replace("{kraken_build_dest_gcs}", str(config.get("kraken_build_dest_gcs", "gs://ml-phi-staff-m277455-p-rsa-us-central1-p-a3d4/refs/kraken_HumanViral_Reference_02-07-2022_modified_SnapGene_modified_mm39_modified")))
            .replace("{kraken_build_db_dir}", str(config.get("kraken_build_db_dir", "/mnt/disks/staff/refs/kraken_HumanViral_Reference_02-07-2022_modified_SnapGene_modified_mm39_modified")))
            .replace("{kraken_build_exec_threads}", str(config.get("kraken_build_exec_threads", 32)))
        )

        with open(output.job, "w") as f:
            f.write(formatted_content)

rule generate_index_build_job_file:
    """
    Module 0C: Generates ssc_index_build.job from ssc_index_build.job.template.
    Configures a single worker VM job to concatenate references and build BWA/samtools indices
    with large attached local storage and high RAM (inherited from header).
    """
    input:
        template="config/ssc_index_build.job.template",
        config_file="config/ssc_config.yaml"
    output:
        job="config/ssc_index_build.job"
    run:
        import shutil, subprocess
        staff_scripts = os.path.join(config.get("output_dir", "/mnt/disks/staff"), "scripts")
        try:
            os.makedirs(staff_scripts, exist_ok=True)
            if os.path.exists("scripts"):
                shutil.copytree("scripts", staff_scripts, dirs_exist_ok=True)
        except Exception:
            bucket = config.get("output_bucket")
            if bucket:
                subprocess.run(f"gsutil -q cp -r scripts/* gs://{bucket}/scripts/ 2>/dev/null || true", shell=True)

        with open(input.template, "r") as f:
            content = f.read()

        gb = str(config.get("genome_build", "hg38"))
        ib_jobexec = str(config.get("index_build_jobexec_dirname", "jobexec_index_build_{genome_build}")).replace("{genome_build}", gb)
        ib_machine = str(config.get("machine_type", "n2-standard-16"))
        ib_threads = str(config.get("threads", 16))

        formatted_content = (
            content.replace("{output_bucket}", str(config["output_bucket"]))
            .replace("{index_build_jobexec_dirname}", ib_jobexec)
            .replace("{machine_type}", ib_machine)
            .replace("{index_build_threads}", ib_threads)
            .replace("{build_vir_cont_index}", str(config.get("build_vir_cont_index", "on")))
            .replace("{build_combined_index}", str(config.get("build_combined_index", "on")))
            .replace("{ref_vir_index}", str(config["ref_vir_index"]))
            .replace("{ref_combined_index}", str(config["ref_combined_index"]))
        )

        with open(output.job, "w") as f:
            f.write(formatted_content)







