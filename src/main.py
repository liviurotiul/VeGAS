import argparse
import subprocess
import os
import sys
import shutil
import warnings
import re

from tqdm import tqdm
from glob import glob

warnings.filterwarnings("ignore")

# ================= Argument Parsing =================
def parse_arguments():
    parser = argparse.ArgumentParser(description="Run the PeGAS pipeline.")
    parser.add_argument("-d", "--data", dest="data", help="Directory containing all the fastq.gz files", required=True)
    parser.add_argument("-o", "--output", dest="output", help="Directory where output files will be saved", required=True)
    parser.add_argument("-c", "--cores", dest="cores", help="The number of cores to use", default=4, type=int)
    parser.add_argument("-r", "--reference", dest="reference", help="Path to folder of reference genomes", required=True)
    parser.add_argument("-t", "--host", dest="host", help="Path to host genomes", required=True)
    parser.add_argument("-w", "--overwrite", dest="overwrite", help="Overwrite the output directory if it exists", action="store_true")
    parser.add_argument("-cc", "--context_cores", dest="context_cores", help="The number of cores to use for context", default=1, type=int)
    parser.add_argument("-q", "--quality", dest="quality", help="Minimum Phred base quality, applied the same way to fastp, the classic assembly and snippy (default: standard settings of each tool)", default=None, type=int)
    parser.add_argument("--vegassnp-port", dest="vegassnp_port", help="Port of the VegasSNP server (default: 8001)", default=8001, type=int)
    parser.add_argument("--no-vegassnp", dest="no_vegassnp", help="Do not start the VegasSNP server after the pipeline", action="store_true")
    return parser.parse_args()

# ================= Logging & Colors =================
RED    = "\033[91m"
YELLOW = "\033[93m"
GREEN  = "\033[92m"
RESET  = "\033[0m"

def log_info(msg):
    tqdm.write(f"{GREEN}[INFO]{RESET} {msg}")

def log_warn(msg):
    tqdm.write(f"{YELLOW}[WARN]{RESET} {msg}")

def log_error(msg):
    tqdm.write(f"{RED}[ERROR]{RESET} {msg}")

def log_fatal(msg):
    tqdm.write(f"{RED}[FATAL]{RESET} {msg}")

# ================= Utility Functions =================
def list_fastq_files(path):
    """Returns a list of all .fastq.gz and .fastq files in the specified path."""
    full_path = os.path.join(path)
    files = glob(os.path.join(full_path, "*.fastq.gz")) + glob(os.path.join(full_path, "*.fastq"))
    return files

def get_core_sample_name(filename):
    """Extracts the core sample name by removing _R1 or _R2 and other suffixes."""
    return os.path.basename(filename).replace("_R1", "").replace("_R2", "").replace(".fastq.gz", "").replace(".fastq", "")

def build_fastq_pairs(fastq_files):
    """Pairs R1 and R2 files based on sample names."""
    pairs = {}
    for file in fastq_files:
        sample = get_core_sample_name(file)
        if sample:
            if sample not in pairs:
                pairs[sample] = {}
            if "_R1" in file or "R1" in file:
                pairs[sample]["R1"] = file
            elif "_R2" in file or "R2" in file:
                pairs[sample]["R2"] = file
    return {s: p for s, p in pairs.items() if "R1" in p and "R2" in p}

def copy_files(base_folder, source_files, destination="raw_data"):
    """Copies files from source directory to destination within base_folder without renaming them."""
    import gzip
    dest_path = os.path.join(base_folder, destination)
    os.makedirs(dest_path, exist_ok=True)
    for src in tqdm(source_files, desc="Copying files"):
        dest = os.path.join(dest_path, os.path.basename(src))

        # Dacă fișierul e .fastq (necomprimat), îl comprimăm la destinație ca .fastq.gz
        if dest.endswith(".fastq") and not dest.endswith(".fastq.gz"):
            dest = dest + ".gz"

        # Move _R1 and _R2 to the end of the filename
        if "R1" in dest:
            dest = dest.replace("_R1", "").replace(".fastq.gz", "_R1.fastq.gz")
        elif "R2" in dest:
            dest = dest.replace("_R2", "").replace(".fastq.gz", "_R2.fastq.gz")

        if not os.path.exists(dest):
            if src.endswith(".fastq") and not src.endswith(".fastq.gz"):
                tqdm.write(f"[pegas] Comprimând '{os.path.basename(src)}' → '{os.path.basename(dest)}'...")
                with open(src, "rb") as f_in, gzip.open(dest, "wb") as f_out:
                    shutil.copyfileobj(f_in, f_out)
            else:
                shutil.copy2(src, dest)
            tqdm.write(f"[pegas] Copiat '{src}' → '{dest}'.")

def remove_extra_files(base_folder, destination, valid_files):
    """Removes unwanted files from the destination directory and clears related data for affected samples."""
    dest_path = os.path.join(base_folder, destination)
    valid_basenames = {os.path.basename(f) for f in valid_files}
    valid_samples = list(set([get_core_sample_name(f) for f in valid_files]))

    # # Remove extra files in the destination directory
    # for file in glob(os.path.join(dest_path, "*")):
    #     if os.path.basename(file) not in valid_basenames:
    #         os.remove(file)
    #         tqdm.write(f"[pegas] Removed '{file}'.")

    # # Remove extra sample directories in the results folder
    # results_path = os.path.join(base_folder, "results")
    # if os.path.exists(results_path):
    #     for folder in os.listdir(results_path):
    #         if folder not in valid_samples:
    #             shutil.rmtree(os.path.join(results_path, folder))
    #             tqdm.write(f"[pegas] Removed 'results/{folder}' directory.")

    # # Remove outdated files in fastqc directory
    # fastqc_path = os.path.join(base_folder, "fastqc")
    # if os.path.exists(fastqc_path):
    #     valid_file_names = [os.path.basename(file).replace(".fastq.gz", "") for file in valid_files]
    #     for file in os.listdir(fastqc_path):
    #         if os.path.basename(file).replace("_fastqc.html", "").replace("_fastqc.zip", "") not in valid_file_names:
    #             os.remove(os.path.join(fastqc_path, file))
    #             tqdm.write(f"[pegas] Removed '{file}'.")

def start_vegassnp(install_path, output_dir, port):
    """Start the VegasSNP server on this machine and return its URL (None if it could not be started).

    Inside the Docker container (run.sh) the server is started by run.sh on the host instead, because
    VegasSNP needs bowtie2/samtools/bcftools on the host and a port the user's browser can reach.
    """
    url = f"http://localhost:{port}/"
    if os.path.exists("/.dockerenv"):
        return None
    repo_root = os.path.dirname(install_path)
    script = os.path.join(repo_root, "scripts", "start_vegassnp_server.sh")
    if not os.path.exists(script):
        return None
    try:
        r = subprocess.run(["bash", script, str(port), os.path.join(os.path.abspath(output_dir), "logs")], cwd=repo_root)
    except OSError:
        return None
    return url if r.returncode == 0 else None

def main():

    install_path = os.path.dirname(os.path.realpath(__file__))

    args = parse_arguments()

    data_dir = args.data
    output_dir = args.output
    cores = args.cores
    overwrite = args.overwrite
    reference = args.reference
    host = args.host
    ccores = args.context_cores
    
    # Check if the data directory exists
    if not os.path.exists(data_dir):
        log_fatal(f"Folderul de date '{data_dir}' nu există.")
        sys.exit(1)
    if os.listdir(data_dir) == []:
        log_fatal(f"Folderul de date '{data_dir}' este gol.")
        sys.exit(1)
    if not os.path.exists(reference):
        log_fatal(f"Folderul de referință '{reference}' nu există.")
        sys.exit(1)
    if os.listdir(reference) == []:
        log_fatal(f"Folderul de referință '{reference}' este gol.")
        sys.exit(1)
    if not os.path.exists(host):
        log_fatal(f"Folderul host '{host}' nu există.")
        sys.exit(1)
    if os.listdir(host) == []:
        log_fatal(f"Folderul host '{host}' este gol.")
        sys.exit(1)
    
    # Build config params as a list (order preserved) to pass to snakemake
    config_params = [
        f"install_path={install_path}",
        f"output_dir={output_dir}",
        f"host_genome={host}",
        f"reference_genome={reference}",
        f"ccores={ccores}",
    ]
    if args.quality is not None:
        config_params.append(f"quality={args.quality}")
    
    # List all FASTQ files in the raw_data_path and raw_data directories
    raw_data_files = list_fastq_files(data_dir)

    # Verificare: detectăm fișiere fără pereche R1/R2 înainte să începem
    startup_warnings = []
    all_pairs = {}
    for f in raw_data_files:
        sample = get_core_sample_name(f)
        if sample not in all_pairs:
            all_pairs[sample] = {}
        if "_R1" in f or "R1" in f:
            all_pairs[sample]["R1"] = os.path.basename(f)
        elif "_R2" in f or "R2" in f:
            all_pairs[sample]["R2"] = os.path.basename(f)

    unpaired = {s: p for s, p in all_pairs.items() if not ("R1" in p and "R2" in p)}
    for sample, found in unpaired.items():
        missing = [x for x in ["R1", "R2"] if x not in found]
        msg = f"Probă ignorată '{sample}': lipsește fișierul {missing} (găsit doar {list(found.keys())})"
        log_warn(msg)
        startup_warnings.append(msg)

    valid_pairs = {s: p for s, p in all_pairs.items() if "R1" in p and "R2" in p}
    if not valid_pairs:
        log_fatal(f"Nu există nicio probă validă cu R1+R2 în '{data_dir}'.")
        log_error("Asigură-te că fișierele au extensia .fastq.gz și conțin _R1_ sau _R2_ în nume.")
        sys.exit(1)

    log_info(f"{len(valid_pairs)} probă(e) validă(e) cu R1+R2: {list(valid_pairs.keys())}")

    # Check if the output directory exists
    if not os.path.exists(output_dir):
        os.makedirs(output_dir)
        tqdm.write(f"[pegas]Created output directory '{output_dir}'")
    else:
        tqdm.write(f"[pegas]Using existing output directory '{output_dir}'")

    # Copy new or modified files from raw_data_path to raw_data
    copy_files(output_dir, raw_data_files, "raw_data")

    # Remove files in output that do not exist in raw_data_path
    remove_extra_files(output_dir, "raw_data", raw_data_files)

    # Build the Snakemake command
    unlock_command = [
        "snakemake",
        "--snakefile", os.path.join(install_path, "Snakefile"),
        "--directory", output_dir,
        "--cores", str(cores),
        "--rerun-incomplete",
        "--use-conda",
        "--unlock"
    ]
    
    command = [
        "snakemake",
        "--snakefile", os.path.join(install_path, "Snakefile"),
        "--directory", output_dir,
        "--cores", str(cores),
        "--rerun-incomplete",
        "--use-conda"
    ]

    command.append("--config")
    unlock_command.append("--config")
    command.extend(config_params)
    unlock_command.extend(config_params)

    # Run the pipeline
    print("Running command:" + " ".join(command))
    # print("Unlock command:" + " ".join(unlock_command))
    # Try unlocking first (non-fatal if it fails)
    try:
        subprocess.run(unlock_command, check=False)
    except Exception:
        tqdm.write("[pegas] Warning: unlock command failed (continuing)")

    result = subprocess.run(command)
    if result.returncode != 0:
        log_error("Pipeline eșuat.")
        if startup_warnings:
            tqdm.write(f"\n{RED}========================================{RESET}")
            tqdm.write(f"{RED}AVERTISMENTE DETECTATE LA PORNIRE:{RESET}")
            for w in startup_warnings:
                tqdm.write(f"{YELLOW}  ⚠ {w}{RESET}")
            tqdm.write(f"{RED}========================================{RESET}\n")
        sys.exit(result.returncode)
    else:
        log_info("Pipeline finalizat cu succes.")
        igv_report_path = os.path.abspath(os.path.join(output_dir, "igv_report.html"))
        tqdm.write(f"\n========================================")
        tqdm.write(f"Raportul IGV HTML este gata!")
        tqdm.write(f"Îl poți accesa din browser la adresa:")
        tqdm.write(f"file://{igv_report_path}")
        if not args.no_vegassnp:
            vegassnp_url = start_vegassnp(install_path, output_dir, args.vegassnp_port)
            if vegassnp_url:
                tqdm.write(f"\nVegasSNP (aliniere + variante, interactiv) rulează la adresa:")
                tqdm.write(vegassnp_url)
            elif not os.path.exists("/.dockerenv"):
                tqdm.write(f"\nVegasSNP nu a putut fi pornit automat. Pornește-l manual:")
                tqdm.write(f"python3 {os.path.join(os.path.dirname(install_path), 'vegasSNP', 'server.py')} --port {args.vegassnp_port}")
        if startup_warnings:
            tqdm.write(f"\n{YELLOW}AVERTISMENTE (probe ignorate):{RESET}")
            for w in startup_warnings:
                tqdm.write(f"{YELLOW}  ⚠ {w}{RESET}")
        tqdm.write(f"========================================\n")

if __name__ == "__main__":
    main()
