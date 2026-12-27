# Start the watcher automatically on Linux

Install this system timer on **one** Slurm submission host. It runs a single
poll one minute after boot and one minute after each poll finishes, without
a user login. Use this timer or a separate scheduler for the same inbox,
never both.

1. Configure [watch.yaml](../../README.md#watch-a-blaze-drop-folder) at
   `/etc/spimprep/watch.yaml` with `backend: slurm` and absolute paths.
   Make the config, Python environment and shared paths available at the
   same locations on the compute nodes.
2. Edit the service to match your installation. Use an unprivileged Slurm
   account with read access to the inbox and write access to the output and
   scratch directories. Match `RequiresMountsFor` to the configured mounts.
   If Slurm needs a custom `PATH` or `SLURM_CONF`, put the values in
   `/etc/spimprep/watch.env` as `NAME=value` lines. The 30-minute timeout
   covers polling and submission only. For `backend: local`, allow enough
   time for all scans processed in one poll.
3. From this directory, verify the edited units and enable the timer.
   **This can submit jobs immediately** if the host has been up for a minute.

```sh
sudo systemd-analyze verify ./spimprep-watch.service ./spimprep-watch.timer
sudo install -m 0644 spimprep-watch.service spimprep-watch.timer /etc/systemd/system/
sudo systemctl daemon-reload
sudo systemctl enable --now spimprep-watch.timer
systemctl list-timers spimprep-watch.timer
sudo journalctl -u spimprep-watch.service -n 30
```

To prevent future polls, run `sudo systemctl disable --now spimprep-watch.timer`.
Any current poll and submitted jobs can finish.
