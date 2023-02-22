# Run your jobs on Super computer
## Schedule jobs on super computer
go to this google calendar and schedule jobs: # of cores and estimate of time
https://calendar.google.com/calendar/u/0/r/week 
## Log in

* Connect to UTK vpn with pulse secure

* Log onto sphinx or centaur (also make sure you have scheduled your jobs)

* Now you will need to secure copy the folder from your personal computer, into your sphinx/centaur home directory
* I used filezilla GUI instead of on command line. 

* Now all R scripts are in a directory on sphinx, so boot up R

## Running R from command line, in Sphinx

```
screen -S NAME THE SCREEN # creates screen
Ctrl + a, Ctrl +d # VERY IMPORTANT; THIS TEMPORARILY DETACHES, SO THAT YOU CAN RE ATTACH
screen -r NAME # reattach screen
```
Then you will need to activate the R environmnent and run this R script 
```
conda activate Renv

Rscript /pickett_shared/projects/brooktrout/LC_Msats/R_scripts/LH_sims_100_23yrs_batch1_test_sphinx.R # change the name of output file

```



Use this command to run your R files on personal/local computer.
```
 & "C:\Program Files\R\R-4.2.2\bin\Rscript.exe" "C:\Users\BeccaJo\OneDrive - University of Tennessee\Desktop\UTK EEB course info\Fitz lab\Brook Trout\GRSM data\LC and donor ms genotypes\LH_diagnostic_loci_hihi_script.R"
```
