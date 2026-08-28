import os

from huggingface_hub import hf_hub_download

repo_id = os.environ.get("HF_REPO_ID")
filename = os.environ.get("HF_FILENAME")
if not repo_id or not filename:
    raise SystemExit("Set HF_REPO_ID and HF_FILENAME before running this downloader.")

# Download an explicitly configured file into the local, ignored data folder.
file_path = hf_hub_download(
    repo_id=repo_id,
    filename=filename,
    repo_type="dataset",
    local_dir="./data",
    # Leave unset for public datasets. For gated data, set HF_TOKEN in the
    # environment rather than storing a credential in source code.
    token=os.environ.get("HF_TOKEN"),
)

print(f"File downloaded to: {file_path}")
