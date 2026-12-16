# Product separation and local retrieval

The P1 checks cover the selectors and disposable local transfers. The
restricted record P1-20261215-v1 contains the Git inventory and findings.
The following diagram describes the routes in the reviewed scripts.
It does not certify current remote contents or permissions.

```text
Setonix nGIST job → scratch original products
  └─ regular / SFH16 uploaders → CANFAR project run folders ← Mac original uploader
                                  ├─ legacy drivers → derived maps and project logs
                                  ├─ Mac selection → further → analysis notebooks
                                  └─ Setonix selection → further scratch backup

Authorised mounted originals → verified local selection → private ngist inputs
Observed cubes + private resources ────────────────────────┐
Private ngist inputs → SIGMAnGO calculations ←────────────┘
  ├─ work/builds → native reader → one private backup version
  ├─ analysis → private tables, figures and validation records
  └─ archive reader + original BINID → reviewed subset → one export version
```

## Writers, readers and inheritance

- The Setonix job writes original FITS and run metadata. The regular
  vcp_scratch_v3tk_v768_to_canfar.sh selector includes ten roles,
  including the continuum. The separate 7000_SFH16 uploader selects
  CONFIG, LOGFILE, SFH maps and weights. The older Mac upload script
  vcp_v3tk_v768_to_canfar.sh omits the continuum and can skip missing
  files. A directory existing on CANFAR cannot establish completeness.
- Legacy processing adds derived maps and wrapper logs to the project
  layout. Treat siblings as potentially visible to anyone with inherited
  project access. The regular nGIST LOGFILE differs from mass_logs,
  sfr_logs and proxy_ewha_logs. Even original CONFIG and LOGFILE may
  contain local identities and paths. Review their contents before any
  release. The local selector preserves their bytes.
- Both Mac wrappers call canfar_further_to_setonix.py with --local.
  Its products(run, g, local) selects regular mask, kinematics, derived
  gas and proxy EW, the selected fit's CONFIG, LOGFILE, SFH maps, weights
  and mass map, plus three regular wrapper logs. At 7000 Å the fit is
  SFH16, and both destinations also take the SFH16 mass log. The Mac
  receives 13 files and Setonix 14, including the extra regular mass
  map on Setonix. At 8900 Å both receive 12. These counts describe the
  selector for one complete cube. Scratch can expire. A backup copy
  needs its own access review, including retained previous versions.
- The archive reader requests original nGIST files by recorded relative
  name and digest for referenced HDUs. A derived map cannot replace
  spatial BINID. Local work, plots, notebook outputs, catalogue tables,
  caches, logs and validation reports remain private. No selector below
  copies those side products. A private native manifest carries integrated
  metadata. Keep it with its complete build. Back up other irreplaceable
  records separately under their own approved scope.
- The parent ICRAR index and the independent SIGMAnGO index have distinct
  histories. Check both before staging. Ignore rules affect untracked
  files only. Do not publish the parent history or use it as a release
  inventory. Review notebook outputs, figures, logs, Git LFS objects
  and historical references independently. No history was rewritten.

## Offline transfer

Use [local_transfer.py](../scripts/local_transfer.py) from the full
checkout with the ICRAR interpreter. This is an operator tool outside
the frozen wheel. It reads mounted files only. Use idle, trusted source
and destination trees with no concurrent writers and an existing private
destination parent. Never point the destination at a team area.
Keep the preview, approval and report outside both trees.

| Selector | Source root | Only eligible content |
| --- | --- | --- |
| original | Parent of nGIST run branches | One untagged regular run's ten original roles or four refit files plus regular CONFIG and binning |
| backup | One completed FRESH-1 manifest directory | manifest.json and every native module named in it, explicitly selected and verified |
| export | Directory containing a reviewed regional export | One exact cube-prefixed FITS filename with region, BINID and checksums |

```sh
export PYTHONPATH=src
python -B -m scripts.local_transfer original "$NGIST_ROOT" IC3392 \
  --band 7000 --variant SFH16
python -B -m scripts.local_transfer backup "$BUILD_DIR" IC3392 \
  --band 7000 --variant regular --module gas --module ewha
python -B -m scripts.local_transfer export "$EXPORT_DIR" IC3392 \
  --band 7000 --variant SFH16 --export IC3392_HII.fits
```

Each preview prints proposed and rejected entries. Subdirectories are
traversed without following symlinks. Missing, ambiguous, linked or empty
selected files fail. Confirm the proposed run, recipient class, file names,
byte sizes and SHA-256 values against independent records. For exports,
inspect the actual fields, mask, headers, provenance and authorised
recipient. The file alone cannot establish a fit variant or authorisation.
A receipt is a comparison input, not a credential. Keep only the approved
inner object in the external JSON file, for example

```json
{
  "run": {"cube": "IC3392", "band": "7000", "variant": "SFH16", "keyword": ""},
  "recipient": "export",
  "files": {"IC3392_HII.fits": {"bytes": 123, "sha256": "replace-with-reviewed-digest"}}
}
```

Replace both placeholders with verified values. To copy locally, repeat
the same command with `--approved "$RECEIPT" --destination "$NEW_VERSION"`.
The tool compares the entire selection, closes and reopens the staged
files to compare sizes and hashes, reserves a fresh version and renames
the verified tree to its payload/ child. For originals this child is an
nGIST root. Use a separate version per selection. Do not merge into
an existing release. Keep prior valid versions. If a failure leaves an
empty reservation or an interrupted staging directory, inspect it privately
and retry with an unused version name. Never treat a partial tree as valid.
The helper provides no remote transfer or ACL changes.

## Deployment checklist

Use independently controlled test identities. Record the date, identity
class, parent and child rules, object version and observed result privately.
All remote tests below remain unverified.

| Check | Expected evidence | Responsible party |
| --- | --- | --- |
| Group inheritance | Inspect parent defaults, child ACLs, owner, effective group membership and permissions on moved and copied objects | CANFAR project and Setonix allocation administrators |
| Team-only identity | List and read a released original. Attempt listing and direct retrieval of a known private object, reports and previous versions. Require denial for both listing and direct access | Project administrator |
| Authorised identity | Read exactly the approved export by path and listing. Confirm sibling and parent restrictions, including after revocation | Data owner and storage administrator |
| Shared links | Check anonymous and unrelated identities, stale links, expiry and revocation against files and directories | Sharing administrator |
| Backup and recovery | Repeat checks on scratch, local disk, snapshots, restored copies and retained versions. Verify restored sizes and digests | Backup custodian and allocation administrator |
| Local copies | Check actual mount semantics, physical access and encryption separately. exFAT mode displays cannot prove per-user isolation | Workstation owner |

The offline tests inject a permission error and interruption, exercise
bad digests and destination collisions, and reopen an earlier valid
version after each failure. They provide no evidence about deployed ACLs.
