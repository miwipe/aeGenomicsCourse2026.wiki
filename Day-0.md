# Introduction to Running Jobs on Mjolnir (Slurm)

**What is Mjølnir?**

Mjølnir is a computing cluster funded by a consortium of principal investigators affiliated with the Globe Institute at the University of Copenhagen. Access to Mjolnir is restricted to employees or collaborators associated with these PIs.

Mjölnir (or Mjolnir for non-Danish keyboards) derives its name from the legendary hammer wielded by the Norse god Thor in Norse mythology. It serves not only as a formidable weapon but also as a divine tool for bestowing blessings.

We chose to name our HPC infrastructure "Mjolnir" as we will be using Mjolnir to hammer vast amounts of big data, effectively address even the smallest research inquiries through powerful computational analysis.

Mjolnir boasts an expansive and continually expanding collection of software and scientific tools, with over 1,000 currently installed and accessible. If a user needs specific tools or databases not yet present on Mjolnir, we strive to accommodate their requests by making them available whenever possible.

This guide introduces the most basic Slurm commands you need to run and manage jobs on the **Mjolnir** cluster.

**What is Slurm and why is it useful?**

Slurm is an open-source workload manager that is widely used on high-performance computing (HPC) clusters. Its main job is to decide how the cluster’s resources—such as CPUs, memory, and GPUs—are shared fairly and efficiently among many users. With Slurm, researchers can run both quick interactive commands and larger, long-running batch jobs in a structured way. It also comes with tools for monitoring jobs, checking resource usage, and cancelling tasks if needed. This makes Slurm especially valuable because it allows multiple users to work on the same powerful system without conflicts, ensuring that the cluster is used effectively and everyone gets a fair share of computing power.

Basic help/info about Mjonir https://mjolnir-ucph.dk/docs/

## Connecting to Mjolnir
To connect to Mjolnir, a connection to the KU-IT VPN is required using Cisco AnyConnect.

There is no exception to this. 

Due to special customization of the software, you can only use Cisco AnyConnect which has to be downloaded from https://vpn.ku.dk. Versions downloaded from other websites or used previously at other institutions will not work. Here you find a link to installation of the VPN https://kunet.ku.dk/employee-guide/ITvejl/VPN%20-%20installation%20.pdf (please note you need a valid KU-ID and password).

Your username is you KU-ID and the associated password.

Unfortunately, we can't help you with problems related to VPN.

Login is only possible when connected to the KU-VPN using Cisco AnyConnect. After you have successfully connected to the VPN, launch your favorite terminal application and type:
```
ssh <KU-ID>@mjolnirgate.unicph.domain # example: ssh npl207@mjolnirgate.unicph.domain 
```
The password here is the one associated with your KU-ID. 
OBS remember to replace <KU-ID> with your own KU user ID. Your password is the same password you have associated with your KU-ID.

Once successful, you enter the one entrance to Mjolnir called **mjolnirgate**. This is a DNS pointing to a physical server (mjolnirgate01fl) and several virtual servers serving as backup. **No heavy computation is allowed** at the resulting login node, neither physical nor virtual server. All computation has to be submitted to the SLURM queue. Only rsync, sftp, editing data, moving data, or similar, is allowed.

For any problems with KU VPN, please go to https://kunet.ku.dk/employee-guide/Pages/IT/Remote-access.aspx or contact KU-IT.  KU-IT contact information can be located here: https://about.ku.dk/organisation/administration/it/

---

## Course folders and data 

This guide explains how to navigate the filesystem, create job scripts, and submit them on the cluster.


### Navigating the Filesystem


Before running or creating jobs, it’s important to work in the correct folder.

Go to the working folder (scratch space):

```
cd /projects/course_3/scratch/
```  

## Creating a personal folder

Let's create a personal folder for you, using `mkdir` and naming it your kuid
```
cd /projects/course_3/scratch/
mkdir <KUID> 
```
and let's change directory to it
```
cd /projects/course_3/scratch/<KUID>
```

**This is where you should always do your work. It is your “scratch” directory where you can create and run files.**


Throughout the course all material needed can be found here:
```
/projects/course_3/data/
```  
You should not and cannot modify files in data/, but you can copy/link them to your scratch directory if needed.

| Command      |  Action                                          |
|---------------------------------|-------------------------------|
| pwd          |  shows your current directory (folder path)      |
| ls           |  lists files and folders in the current directory|
| cd folder/   |  change into a folder                            |
| cd ..        |  tree-like overview of files and folders         |
| tree         |  go one level up                                 |
| mkdir        |  make a directory                                |
| ln -s        |  create a symbolic link to a file                |

Visual overview with tree:
```
tree /projects/course_3/data/
```
This gives a tree-like overview of files and folders, like this.


We are all set now, lets look at how to use the server and slurm system:

## Submitting Jobs Example

Now lets try and submit a simple job following the steps below:

### `srun`
`srun` is used to run a command directly on the compute nodes. This is useful for interactive or quick jobs.

Simple Example:
```
srun --time=00:10:00 --ntasks=1 hostname
```
--time=00:10:00 : run for max 10 minutes
--ntasks=1 : request 1 task (CPU core)
hostname : the command to run (here it prints the machine name)

Interactive Session Example (open a shell on a compute node):
```
srun --account=teaching --reservation=3610-26-00-00 --cpus-per-task=2 --mem=1G --time=00:05:00 --pty bash
```
--account=teaching : tells the system "charge this job to the teaching account."
--reservation=3610-26-00-00 : ensures the job runs inside the reserved resources for the course.
--pty bash : start an interactive bash shell on a compute node

`Press Ctrl+D to end the interactivate bash shell`

Useful when you want to test commands before putting them into a job script
### `sbatch`
`sbatch` is used to submit jobs via a script. This is the most common way to run longer or more complex jobs.

### Let's create a job script (job.sh)

For _**longer or more complex jobs**_, you’ll use `sbatch`. First, create the script file.
We’ll use `nano`, which is one of the simplest command-line text editors in Linux. When you open it, the screen becomes an editor where you can type or paste text. At the bottom of the screen, nano shows shortcuts like ^X (exit), ^O (save). Here, ^ means the Ctrl key.

Open a new file with nano:
```
nano job.sh
```
Example job script (job.sh), copy the text and paste it into nano (in the terminal):

```
#!/bin/bash
#SBATCH --account=teaching
#SBATCH --reservation=3610-26-00-00 
#SBATCH --cpus-per-task=1
#SBATCH --mem=10G
#SBATCH --time=00:01:00
#SBATCH --job-name=my_job
#SBATCH --output=output_log.txt

echo "Hello from Mjolnir!"
```

To save and exit nano do:

`Press Ctrl+O, then Enter`

`Press Ctrl+X to exit`


Submit it with:
```bash
sbatch --time=00:05:00 --cpus-per-task=1 --ntasks=1 --mem=1G job.sh
```

Now lets check the output_log.txt 

```
more output_hello_log.txt 
```
`it should now contain 
[<KUID>@mjolnirgate01fl ~]$ more output_log.txt 
Hello from Mjolnir!`



---

## Monitoring and Controlling Jobs

### `squeue` (or `sjob` if available on Mjolnir)
Shows the jobs in the queue.
```bash
squeue -u <KU-ID>
```
- `-u <KU-ID>`: only show your jobs

### `scontrol`
Gives detailed info about jobs.

**Example:**
```bash
scontrol show job <jobid>
```

### `sacct`
Shows accounting information (what ran, how long, how many resources used etc).

**Example:**
```bash
sacct -u <KU-ID> --format=JobID,JobName,Partition,AllocCPUs,State,ExitCode,Elapsed
```

### `scancel`
Cancels a job.

**Example:**
```bash
scancel <jobid>
```

---

## Typical Workflow
Here is a typical workflow for a job submission

1. Write a job script (`job.sh`)  
2. Check available ressources on the cluser `sinfo`
2. Submit it with `sbatch job.sh`  
3. Check status with `squeue -u <KU-ID>`  
4. If needed, get details with `scontrol show job <jobid>`  
5. After completion, check results with `sacct -j <jobid>`  
6. Cancel jobs (if necessary) with `scancel <jobid>`

---

## Quick Reference

| Command        | Purpose                                                  |
|----------------|----------------------------------------------------------|
| `sinfo`        | Shows the general state of partitions (queues) and nodes |
| `srun`         | Run interactively / test commands                        |
| `sbatch`       | Submit a job script                                      |
| `squeue`/`sjob`| List running and pending jobs                            |
| `scontrol`     | Show detailed job information                            |
| `sacct`        | Show accounting info (history, usage)                    |
| `scancel`      | Cancel a job                                             |

---

✅ With these commands completed you are setup for the exercises and can now run jobs on **Mjolnir**!

## HPC/Slurm Best Practices

Follow these guidelines to make efficient and fair use of the cluster:

- **Don’t compute on login nodes**  
  Use `salloc` or `srun --pty bash` for interactive work, and `sbatch` for everything else.  
  Log out when you’re done.

- **Request only what you need**  
  Right-size `--time`, `--mem` (or `--mem-per-cpu`), `--cpus-per-task`, and GPUs.  
  Over-requesting slows everyone down and can reduce your priority. And eventual mean your data is done later than needed.

- **Set clear job names & logs**  
  Example:  
`  --job-name=align -o slurm-%x-%j.out -e slurm-%x-%j.err`

