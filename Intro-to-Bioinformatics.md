### Introduction
This is a working document of all the code and pipelines I am using for my dissertation work. I will attempt to explain the usage of them as I go along, documenting all my file locations on the Roar Collab cluster in the dut374 allocation. 

This document will contain a step-by-step explanation of everything that I have done or am doing, making note of troubleshooting steps along the way. Code will be in specially formatted boxes for readability. You can find all of my pipelines/code on my github account. 

### Beginning Bioinformatics and the Command Line
Starting any project is difficult, but can be confounded by a steep learning curve, such as understanding the command line and basic coding commands. If you are unfamiliar with these, I am providing a brief overview of how to navigate through the command line here. If you are already familiar, you can skip this section. 

### Navigating the command line

There are a few basic commands to know and use. The first one you should know is `pwd`, which will print your working directory, telling you where you are. 
To change where you are, the command `cd` (change directory) is your friend. Just just `cd /path/to/new/directory` to get to a forward directory or `cd ..` to move backwards (into the parent directory). You can also use `cd ~` (with a tilde) to get to your root directory. What this root directory is depends on your system. 
To see what is inside a directory, the command `ls` will list out everything in there. However, this is a basic command, so it won't give you details on the file size, who made the file, and when it was made, for example. To do that, `ls -alth` will give you the list of objects in the directory with their file sizes in a human readable format, list them chronologically (file closest to the bottom is most recent), tell you know made the file, and its permissions. This is the list command I use the most, so I made a shortcut for it so I don't have to type out so many letters. I will go into making shortcuts (aliases) later on. 

### Directories

Directories are essentially folders that can hold files and other directories. To make one of these, the command `mkdir` (make directory) directory-name will make a new directory inside your current directory. To remove a directory, you need a special command `rmdir` which will delete an empty directory. 

### Moving, deleting, etc
To move a file to a different directory (or rename a file), use the command `mv file/name path/to/new/location`. To rename a file, use `mv file-name new-file-name`. That will rename the file and keep it inside the same directory. Want to copy a file to a new directory without moving it? The command `cp` will copy the file. Use it the same as the `mv` command and it will simply copy the file over to a new location. 

### Aliases

Creating new aliases (or shortcuts) will vastly speed up your coding process. Instead of having to type out the whole path to a directory that you use often, you can make a shortcut command that will take you there with fewer keystrokes. 
For instance, I have an alias that takes me right to my own directory, one that combines `ls -arlth` into one `lh`. The way you make aliases is by going into your .bashrc file. Your bashrc lives in your personal home directory, which you can access by doing `cd ~`. Because it's a file, not a directory, you can access it using a file editor. I use VSCode (and you should, too!), which opens the file in the editor of my choice. Alternatively, you can use things like  `nano .bashrc` or `vi .bashrc` to open and edit the file. In the section `#list of paths to commonly used directories` (if you have it), you can make your shortcuts here. 
Here are some of the shortcuts I use. Aliases are slightly different in that instead of paths, they use commands. Note that shortcuts (what I call them) use quotes around the path, and aliases use single quotes. For aliases, you can just use the alias `stat` for instance. For shortcuts, you can use `cd $shortcut`.

```
export shortcut="/path/to/shortcut/place"
alias stat='squeue -u username'
alias lh='ls -arlth'
alias ca='conda activate'
alias ma='mamba activate'
```
### Snakemake and snakefiles
I've found that a lot of grad students and PIs alike in my field (evolutionary biology) are not bioinformaticians. Unfortunately for them, this means that their code is not written as efficiently and concisely as it could be, leading to reproducibility and scaling errors, among many others. For instance, when sent a piece of code from a collaborator, I would have to make changes all over the file, making sure that I have the proper packages installed, my file paths are corrected, and that I adjust all the parameters for my own project. The code writer might not have written out why they chose the parameters they did, meaning I know have to look up all the packages to understand which parameters I should chose for my own work (and to an extent - you should do this anyways!). Additionally, a lot of people will submit jobs to the supercomputer individually without parallelizing their script, meaning that the cluster will have to run one sample at a time through a loop. This is highly inefficient given that we are working with a supercomputer with a lot of power!

There are several different ways to make a workflow (or pipeline) more efficient. One of these is an awesome tool called Snakemake. This workflow program was generated by a bioinformatician to automate a lot of processes we do on a daily basis with a dataset. It's fully customizable and scalable, too. I can send my code to someone else and they can make a couple small changes and run their sequences through my pipeline with ease! 

There are a lot of great articles and videos on snakemake, so I won't go into too much detail on all the ways it can make your life better. I'll go over how I use it in my workflows so that the code snippets below will be more understandable to the reader. 

The first thing you need to know is that snakefiles are made up of rules. Each of these rules is a small part of your workflow and defines something specific you want to run. You'll see them used in the page on initial set-up.