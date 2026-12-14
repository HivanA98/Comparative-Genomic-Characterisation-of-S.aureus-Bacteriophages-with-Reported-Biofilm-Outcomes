import argparse
import os
import re
import sys


def clean_header(raw_header: str, fallback_name: str, seen_headers: set) -> str:
    text = raw_header.lstrip(">").strip()
    if not text:
        text = fallback_name

    # Ubah seluruh spasi/whitespace menjadi underscore (_)
    text = re.sub(r"\s+", "_", text)
    # Sisakan hanya karakter aman untuk parser R/VIRIDIC (alfanumerik, _, ., -)
    text = re.sub(r"[^A-Za-z0-9_.-]", "_", text)
    text = re.sub(r"_+", "_", text).strip("_")

    # Jamin setiap header unik di dalam satu file .fna hasil gabungan
    base_id = text
    counter = 2
    while text in seen_headers:
        text = f"{base_id}_{counter}"
        counter += 1

    seen_headers.add(text)
    return f">{text}"


def merge_subfolder(subfolder_path: str, output_file: str) -> tuple[int, int]:
    if " " in os.path.basename(output_file):
        raise ValueError(f"Nama file output mengandung spasi: {os.path.basename(output_file)}")

    fna_files = sorted(
        f for f in os.listdir(subfolder_path)
        if f.lower().endswith(".fna")
        and os.path.isfile(os.path.join(subfolder_path, f))
        and os.path.abspath(os.path.join(subfolder_path, f)) != os.path.abspath(output_file)
    )

    if not fna_files:
        return 0, 0

    os.makedirs(os.path.dirname(output_file), exist_ok=True)
    seen_headers = set()
    total_seqs = 0

    with open(output_file, "w", encoding="utf-8", newline="\n") as out_fh:
        for fname in fna_files:
            fpath = os.path.join(subfolder_path, fname)
            base_fallback = os.path.splitext(fname)[0]
            with open(fpath, "r", encoding="utf-8", errors="replace") as in_fh:
                for line in in_fh:
                    line = line.strip()
                    if not line:
                        continue
                    if line.startswith(">"):
                        header = clean_header(line, base_fallback, seen_headers)
                        out_fh.write(header + "\n")
                        total_seqs += 1
                    else:
                        seq_clean = re.sub(r"\s+", "", line)
                        out_fh.write(seq_clean + "\n")

    return len(fna_files), total_seqs


def main():
    parser = argparse.ArgumentParser(
        description="Gabungkan file .fna per subfolder menjadi 1 file .fna per subfolder tanpa spasi untuk VIRIDIC."
    )
    parser.add_argument(
        "-i", "--input-root",
        required=True,
        help="Folder induk yang berisi subfolder-subfolder host "
             "(parent folder holding one sub-folder per host set)"
    )
    parser.add_argument(
        "-o", "--output-dir",
        required=True,
        help="Folder tujuan penyimpanan hasil .fna per subfolder "
             "(destination folder for the merged .fna of each set)"
    )
    args = parser.parse_args()

    input_root = os.path.abspath(args.input_root)
    output_dir = os.path.abspath(args.output_dir)

    if not os.path.isdir(input_root):
        print(f"[ERROR] Folder input tidak ditemukan: {input_root}")
        sys.exit(1)

    subfolders = sorted(
        d for d in os.listdir(input_root)
        if os.path.isdir(os.path.join(input_root, d))
    )

    if not subfolders:
        print(f"[ERROR] Tidak ada subfolder di dalam: {input_root}")
        sys.exit(1)

    os.makedirs(output_dir, exist_ok=True)
    print(f"[INFO] Sumber  : {input_root}")
    print(f"[INFO] Tujuan  : {output_dir}\n")

    processed_folders = 0
    for sub in subfolders:
        sub_path = os.path.join(input_root, sub)
        clean_sub_name = re.sub(r"\s+", "_", sub)
        out_path = os.path.join(output_dir, f"{clean_sub_name}.fna")

        n_files, n_seqs = merge_subfolder(sub_path, out_path)
        if n_files == 0:
            print(f"[SKIP] {sub:<20} -> Tidak ditemukan file .fna")
        else:
            processed_folders += 1
            print(f"[OK]   {sub:<20} -> {n_files:>3} file ({n_seqs:>3} sekuens) => {clean_sub_name}.fna")

    print(f"\n[RINGKASAN] Total {processed_folders} file .fna per subfolder berhasil dibuat di {output_dir}")


if __name__ == "__main__":
    main()