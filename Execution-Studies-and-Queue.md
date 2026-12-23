# Execution, studies and queue

## Local-first, cluster-capable (ADR 0002)

- **A classical run needs only `ucmd`, a system package and `run.toml`:** no scheduler, MPI, network,
  external program or Python.
- **Everything heavier is opt-in** and built from the same pieces: external providers (bridge
  processes, also on other nodes over TCP), GPU backends, campaigns.
- **Scheduler code lives in the execution layer only.** Running many jobs is a separate thin layer;
  the planned `ucmd-launch` will have pluggable executors (`local` first, SLURM later). Until then the
  study driver and the job queue below do this work.
- **Packages and `run.toml` are location-independent.** Machine-specific settings (executable
  paths, scratch directories, core counts, GPU backend) live in the per-machine profile
  ([Specification](Specification#machine-profile)).

## Studies (ADR 0011)

A **study** answers one question with many simulations: a temperature scan, a parameter series, a
convergence test. Every study has the same layout, so that months later each run can be found and
its origin is clear.

```
studies/
└── YYYY-MM-DD_<short-name>/           one question; the date it was planned
    ├── study.toml                     the plan: systems, conditions, protocol    (git)
    ├── README.md                      the question, the protocol, the caveats    (git)
    ├── INDEX.md, index.json           contents, progress, key numbers (generated)
    ├── systems/<system>/              recipe copy, built and minimized packages, logs, status.json
    ├── runs/<system>/<condition>/     run.toml, run.log, status.json, out/
    ├── views/<view>/…                 symbolic links into runs/, sorted another way
    └── logs/driver.log                what the driver did, with times
```

Rules:

1. New question, new study. A finished study gets no new conditions.
2. The plan is fixed once runs exist; the driver refuses a run whose input would change.
3. Git holds the plans, not the data. Conclusions go into a report with the numbers.
4. Never edit inside `runs/` by hand.
5. A script that runs the engine itself ends with the shared completion check
   (`tools/study/run_complete.py`): exit 0 complete, 3 stopped at the time limit, 1 failed.

```sh
python3 tools/study/ucmd_study.py plan|run|status|stop studies/<study>
```

## The job queue

All GPU work and long CPU work goes through the queue (`tools/queue/`, design
[`docs/design/queue.md`](https://github.com/mines-of-morja/UnitcellMD/blob/main/docs/design/queue.md)),
so that two jobs never meet on one GPU and the author sees the whole plan on a dashboard
(http://127.0.0.1:8765 on the server).

- **Nouns.** A *job* is one unit of work (a study's runs, or a command). A *resource* is something
  that can do a job (a GPU, a CPU). A *node* is a machine that has resources. A job needs a resource
  *kind*, given as a tag (`gpu-hip-mixed`, `gpu-hip-double`, `gpu-hip-mixed-pol`,
  `gpu-hip-double-pol`, `cpu`, `cpu-light`), never a host.
- **Server and workers.** The workstation is the server: it owns the job list, the studies and the
  results. Workers on the LAN pull: they register, send a heartbeat, and ask for the best job whose
  needs they meet. A worker without a heartbeat for two minutes loses its job: it goes back to
  *queued*, and a study job continues from its last checkpoint.
- **A job is data, never a command from the network.** A study job names a study folder; the
  worker runs its own clone's study driver on it, with the machine profile and engine its own
  configuration sets for the resource tag (a worker on another computer mounts the server's
  `studies/` folder). Command jobs can only be written to the spool on the server machine.
- **Scheduling:** priorities, `--after` dependencies (a failed predecessor never releases a job),
  an engine build and machine profile per resource tag in the worker's configuration.
- **Failures are triaged, never retried silently:** failed jobs stay on a list until a decision
  (`ok`, `requeue`, `issue`, `close`) is recorded.
- **Notifications:** each finished job can send a PDF report and an outlook of how long CPU and GPU
  stay busy.

```sh
python3 tools/queue/ucmd_queue.py jobs                                   # look first
python3 tools/queue/ucmd_queue.py submit study STUDY --needs gpu-hip-mixed --as <session>
python3 tools/queue/ucmd_queue.py submit command --needs cpu --as <session> -- <argv...>
python3 tools/queue/ucmd_queue.py serve                                  # server + dashboard
python3 tools/queue/ucmd_queue.py work --worker NAME                     # a worker
```

Machine settings live in `~/.config/ucmd/queue.toml`. A *task* (in `docs/tasks.toml`) is work for a
person or an agent; a *job* is compute for a worker. Submitting a job is not approval of the science:
parameters and criteria still need the author.

## The GPU worker

The GPU runs OpenMM inside a Docker image built on a ROCm base image
(`ucmd-openmm:gfx906` for the Radeon VII / MI50 class card). The worker's configuration gives each
resource tag a machine profile and, optionally, the `ucmd` binary. The profile names the
`ucmd-openmm` wrapper, the platform (HIP or OpenCL) and the precision; the bridge that runs is the
source tree next to that wrapper, so it follows the profile, not the `ucmd` binary. The engine
binary always computes the CPU reference single point before it hands a run to the container
([Engine](Engine#the-openmm-backend)).

## Clusters

Cluster use is planned, not built. The SLURM executor of `ucmd-launch` (PLAN.md A2.2) is deferred
until a cluster account exists. The first cluster work planned is quantum chemistry too large for
the workstation, run as Slurm job arrays from `tools/qm` (tasks HPC-0 to HPC-6 in `docs/tasks.toml`):
one EC–EC dimer at SAPT2+(3)δMP2/aug-cc-pVTZ took about 48 core-hours. The dynamics stay on the
workstation. Nothing in a package or `run.toml` changes for a cluster run.
