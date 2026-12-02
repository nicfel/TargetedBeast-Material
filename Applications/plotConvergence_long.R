library(stringr)
library(seqinr)
library(ggplot2)
library(gridExtra)
library("colorblindr")
library("coda")

# Clear workspace
rm(list=ls())

source("burnin_utils.R")   # must come AFTER rm(list=ls()), or it wipes the functions

burnin = 0.2
totOffset = 0.35
# Set the directory to the directory of the file
# works when sourced in RStudio; falls through under Rscript, where the working directory
# is already Applications/
this.dir <- tryCatch(dirname(parent.frame(2)$ofile), error = function(e) NULL)
if (!is.null(this.dir) && is.character(this.dir)) setwd(this.dir)

targeted="#d95f02"
default="#1b9e77"

colors = c("Targeted"="#e41a1c", Default="#377eb8", Intervals="#984ea3")
additional_colors = c("Parsimony Only"="#ff7f00", "other1"="#4daf4a", "other2"="#f781bf", "other3"="#a65628","other4"="#ffff33", "colorgrey"="#999999")


ESS_Target = 100

# ESS via coda::effectiveSize (coda's AR-based spectral estimator). Replaces the
# hand-rolled initial-positive-sequence estimator used previously, so every figure
# in the paper uses one definition. NOTE: coda reports higher ESS than Tracer on
# slowly drifting traces -- on WNV Default's posterior it gives ~237 against Tracer's
# ~26, and stays near 237 at every burn-in from 0.1 to 0.9.
effectiveSize <- function(x, max_lag = NULL) {
  as.numeric(coda::effectiveSize(as.mcmc(as.numeric(x))))
}


# Reading every log and computing its ESS takes minutes and does not change when only
# the figure layout is being adjusted. The parsed tables are therefore cached; set
# PLOT_ONLY=1 in the environment to skip straight to the plotting using that cache.
cache_file <- "cache_plotConvergence_long.rds"
plot_only  <- nzchar(Sys.getenv("PLOT_ONLY")) && file.exists(cache_file)

# get all log files in out that contain default
logFiles <- list.files(path = "out_long", pattern = "\\.log", full.names = TRUE)

data_convergence = data.frame()
posterior = data.frame()
posterior_combined = data.frame()
time_to_convergence = data.frame()
# leafs = c("infB"=1978, "h3n2"=5000, "wnv"=2664, "mpxv"=1579)

# remove any files that contain Default
logFiles <- logFiles[!grepl("Default", logFiles)]
# remove sars from the log files
logFiles <- logFiles[!grepl("sars", logFiles, ignore.case = TRUE)]
# remove the LogNormal-clock runs (separate experiment, not part of this figure)
logFiles <- logFiles[!grepl("LogNormal", logFiles)]
# remove the uniform-edge-selection runs (separate experiment, see plotUniformComparison.R).
# Their names carry an extra "_Uniform" field, so the str_split below would otherwise read
# "Uniform" as the sample count and invent a dataset with no Default/Intervals/Targeted runs.
logFiles <- logFiles[!grepl("Uniform", logFiles)]


# get all potential datasets based on the names of the log files
datasets = c()
for (logFile in logFiles) {
  # remove out/, .log and replace _Default_ with _ a
  tmp <- str_replace(logFile, "out_long/", "")
  tmp <- str_replace(tmp, "\\.log", "")
  # split on _
  name = str_split(tmp, "_")[[1]]
  datasets = c(datasets, paste(name[[1]], name[[2]], "\n", name[[4]], "samples"))
}  

datasets = unique(datasets)

# loop over the files
if (!plot_only) for (logFile in logFiles) {
  print(logFile)
  # remove out/, .log and replace _Default_ with _ a
  tmp <- str_replace(logFile, "out_long/", "")
  tmp <- str_replace(tmp, "\\.log", "")
  # split on _
  name = str_split(tmp, "_")[[1]]
  # read the log file
  log <- read.table(logFile, header = TRUE, sep="\t",fill = TRUE)
  # remove any line if there is a NA anywhere
  if (any(is.na(log))){
    ind = which(apply(log, 1, function(x) any(is.na(x))))
    log = log[-ind,]
    # overwrite the log file
    write.table(log, logFile, sep="\t", row.names=FALSE)
  }
  
  # read in the corresponding out file line by line and look for any lines with seconds in them
  outLine = readLines(gsub(".log", ".out", logFile))
  # only keep lines that contain seconds
  outLine = outLine[grepl("seconds", outLine)]
  # split on \\s and convert the fourth group to numeric
  tmp = str_split(outLine, "\\s+")
  total_seconds = 0
  for (i in seq(1, length(tmp), 1)){
    if (length(tmp[[i]])>4){
      total_seconds = total_seconds + as.numeric(tmp[[i]][4])
    }
  }

  # read in the default file for comparison, if is targeted, use intervals, if is intervals, use default
  if (grepl("Targeted", name[[3]])){
    companme = "Targeted"
  } else {
    companme = "Default"
  }
  burnincomp = "Targeted"
  
  log.default <- read.table(str_replace(logFile, name[[3]], companme), header = TRUE, sep="\t", fill = TRUE)
  log.burnincomp <- read.table(str_replace(logFile, name[[3]], burnincomp), header = TRUE, sep="\t", fill = TRUE)
  
  ## get the corresponding out file and total computation time
  outLine.default = readLines(gsub(".log", ".out", str_replace(logFile, name[[3]], companme)))
  # only keep lines that contain seconds
  outLine.default = outLine.default[grepl("seconds", outLine.default)]
  # split on \\s and convert the fourth group to numeric
  tmp.default = str_split(outLine.default, "\\s+")
  total_seconds.default = 0
  for (i in seq(1, length(tmp.default), 1)){
    if (length(tmp.default[[i]])>4){
      total_seconds.default = total_seconds.default + as.numeric(tmp.default[[i]][4])
    }
  }
  
  if (any(is.na(log.default))){
    ind = which(apply(log.default, 1, function(x) any(is.na(x))))
    log.default = log.default[-ind,]
  }
  
  # calculate the ESS value for the posterior, likelihood and prior
  for (header in c("posterior", "likelihood", "prior")) {
    # initialise so an undefined branch (e.g. low ESS) doesn't leak a stale
    # value from a previous loop iteration
    samples_to_converges = NA
    samples_to_converges.default = NA
    subset_log = log[round(nrow(log)*burnin):nrow(log),]
    subset_log_default = log.default[round(nrow(log.default)*burnin):nrow(log.default),]

    ess <- effectiveSize(subset_log[,header])
    ess.default <- effectiveSize(subset_log_default[,header])

    low_ESS = ess<ESS_Target
    low_ESS_default = ess.default<ESS_Target

    samples = max(subset_log[, "Sample"])-min(subset_log[, "Sample"])
    samples.default = max(subset_log_default[, "Sample"])-min(subset_log_default[, "Sample"])
    
    ratio = (ess/samples) / (ess.default/samples.default)

    # Burn-in: the first logged iteration followed by 10 consecutive iterations inside the
    # 95% HPD of the stationary phase, AND whose next 1000 iterations average within one
    # standard deviation of the stationary mean. The first condition is local, so it
    # resolves short burn-ins; the second stops a chain being credited while it is still
    # drifting through the HPD. See burnin_utils.R.
    #
    # The stationary phase is pooled over ALL replicates of the reference method rather
    # than taken from the second half of one chain, so the target is not itself noisy.
    ref <- reference_interval(logFile, header, name[[3]])
    i_first         <- combined_arrival_index(log[, header],         ref)
    i_first_default <- combined_arrival_index(log.default[, header], ref)
    first_sample         <- if (is.na(i_first))         NA else i_first
    # NA means the chain never reached stationarity; the old code substituted the chain
    # length here, which turns a failure to converge into a finite burn-in
    first_sample_default <- if (is.na(i_first_default)) NA else i_first_default

    dataset_name = paste(name[[1]],name[[2]], "\n",  name[[4]], "samples")
    
    x_val = which(datasets == dataset_name)
    
    if (grepl("Targeted", name[[3]])){
      offset = totOffset
    } else {
      offset = 0
    }
    
    comparison_method = "Default"
    plot=T
    if (grepl("Targeted", name[[3]])){
      comparison_method = "Intervals"
      plot=F
    }
    
    # compute the minimum time to convergence for estimated burnin periods where
    # the ESS is above 100
    print("start time to ess calc")
    if (!low_ESS){
      vals = log[,header]
      k=NA
      for (j in seq(ifelse(is.na(first_sample), 1, first_sample), length(vals)-ESS_Target)){
        # calculate the ESS
        ess_val = effectiveSize(vals[j:length(vals)])
        if (ess_val>ESS_Target){
          k = length(vals)
          while (ess_val>ESS_Target){
            # find the first sample where the ESS is less than 100
            momentum = (k - k*ESS_Target/ess_val)/4
            momentum = as.numeric(ceiling(momentum))
            k = round(k-momentum)
            ess_val = effectiveSize(vals[j:k])
          }
          # increase k again until the ESS is above 100
          for (i in seq(k, length(vals)-ESS_Target)){
            ess_val = effectiveSize(vals[j:i])
            if (ess_val>ESS_Target){
              k = i
              break
            }
          }
          samples_to_converges = log[k, "Sample"]
          break
        }
      }
      # calculate the time to convergence
      # get the ratio of sample
      print("a")
      ratio = samples_to_converges/max(log[, "Sample"])
    }
    if (is.na(k) || low_ESS){
      ratio = 1
    }
    time_to_convergence = rbind(time_to_convergence,
                                 data.frame( x = x_val+offset,
                                            dataset = dataset_name,
                                            rep = name[[5]],
                                            samples = samples_to_converges,
                                            header = header,
                                            low_ESS = low_ESS,
                                            method=name[[3]],
                                            time = total_seconds*ratio))
    print("b")
    if (plot){
      if (!low_ESS_default){
        # do the same for default
        vals = log.default[,header]
        k=NA
        print("b1")
        for (j in seq(ifelse(is.na(first_sample_default), 1, first_sample_default), length(vals)-ESS_Target)){
          # calculate the ESS
          ess_val = effectiveSize(vals[j:length(vals)])

          if (ess_val>ESS_Target){
            k = length(vals)
            while (ess_val>ESS_Target){
              # find the first sample where the ESS is less than 100
              momentum = (k - k*ESS_Target/ess_val)/4
              momentum = ceiling(momentum)
              k = round(k-momentum)
              ess_val = effectiveSize(vals[j:k])
            }
            print("b2")
            # increase k again until the ESS is above 100
            for (i in seq(k, length(vals)-ESS_Target)){
              ess_val = effectiveSize(vals[j:i])
              if (ess_val>ESS_Target){
                k = i
                break
              }
            }
            samples_to_converges.default = log.default[k, "Sample"]
            break
          }
        }
        # calculate the time to convergence
        # get the ratio of sample
        print("a")
        ratio = samples_to_converges.default/max(log.default[, "Sample"])
      }
      if (is.na(k) || low_ESS_default){
        ratio = 1
      }
      time_to_convergence = rbind(time_to_convergence,
                                   data.frame( x = x_val-totOffset,
                                              dataset = dataset_name,
                                              rep = name[[5]],
                                              samples = samples_to_converges.default,
                                              header = header,
                                              low_ESS = low_ESS_default,
                                              method=comparison_method,
                                              time = total_seconds.default*ratio))
    }
    
    
    data_convergence <- rbind(data_convergence, 
                              data.frame( x = x_val+offset,
                                        dataset = dataset_name, 
                                         rep = name[[5]],
                                         name = "individual",
                                         samples = samples,
                                         header = header, 
                                         method=name[[3]],
                                         ess = ess,
                                         plot=T,
                                         time = total_seconds*(1-burnin),
                                         burnin = if (is.na(first_sample)) NA else log[first_sample, "Sample"]))
    data_convergence <- rbind(data_convergence, 
                              data.frame( x = x_val-totOffset,
                                          dataset = dataset_name, 
                                         rep = name[[5]],
                                         name = "individual",
                                         samples = samples,
                                         header = header, 
                                         method=comparison_method,
                                         ess = ess.default,
                                         plot=plot,
                                         time = total_seconds.default*(1-burnin),
                                         burnin = if (is.na(first_sample_default)) NA else log.default[first_sample_default, "Sample"]))
    
    
    posterior <- rbind(posterior, 
                       data.frame(dataset = dataset_name, 
                                  rep = name[[5]],
                                  samples = log[round(nrow(log)*0.01):nrow(log), "Sample"],
                                  header = header, 
                                  method=name[[3]],
                                  value=log[round(nrow(log)*0.01):nrow(log),header]))
    posterior <- rbind(posterior,
                       data.frame(dataset = dataset_name, 
                                  rep = name[[5]],
                                  samples = log.default[round(nrow(log.default)*0.01):nrow(log.default), "Sample"],
                                  header = header, 
                                  method=comparison_method,
                                  value=log.default[round(nrow(log.default)*0.01):nrow(log.default),header]))
    
    posterior_combined  = rbind(posterior_combined, 
                                data.frame(dataset = dataset_name, 
                                           samples = log[round(nrow(log)*burnin):nrow(log), "Sample"],
                                           rep = name[[5]],
                                           header = header, 
                                           method=name[[3]],
                                           time = total_seconds*(1-burnin),
                                           value=log[round(nrow(log)*burnin):nrow(log),header]))
    if (plot){
      posterior_combined  = rbind(posterior_combined,
                                  data.frame(dataset = dataset_name, 
                                             samples = log.default[round(nrow(log.default)*burnin):nrow(log.default), "Sample"],
                                             rep = name[[5]],
                                             header = header, 
                                             method=comparison_method,
                                             time = total_seconds.default*(1-burnin),
                                             value=log.default[round(nrow(log.default)*burnin):nrow(log.default),header]))
    }
  }
  
}



if (plot_only) {
  cached <- readRDS(cache_file)
  data_convergence   <- cached$data_convergence
  posterior_combined <- cached$posterior_combined
  time_to_convergence <- cached$time_to_convergence
  datasets           <- cached$datasets
} else {
  saveRDS(list(data_convergence = data_convergence,
               posterior_combined = posterior_combined,
               time_to_convergence = time_to_convergence,
               datasets = datasets), cache_file)
}

methods = c("Default",  "Intervals", "Targeted")
offset = c(-totOffset, 0, totOffset)
for (dataset in unique(posterior_combined$dataset)){
  for (header in c("posterior", "likelihood", "prior")){
    
    cc=1
    for (c in methods){
      total_samples = 0
      total_time = 0
      for (r in unique(posterior_combined$rep)){
        # get the values for the samples
        vals = posterior_combined[posterior_combined$dataset == dataset & 
                                  posterior_combined$method == c &
                                  posterior_combined$header == header &
                                  posterior_combined$rep == r, c("samples", "time")]
        total_samples = total_samples + max(vals[[1]]) - min(vals[[1]])
        total_time = total_time + vals[[2]][1]
      }

      vals = posterior_combined[posterior_combined$dataset == dataset & 
                                  posterior_combined$method == c &
                                  posterior_combined$header == header, "value"]
      
      x_val = which(datasets == dataset)
      ess = effectiveSize(vals)
      
      
      data_convergence <- rbind(data_convergence, 
                                data.frame( x = x_val+offset[cc],
                                            dataset = dataset, 
                                            rep = "combined",
                                            name = "combined",
                                            samples = total_samples,
                                            header = header, 
                                            method=c,
                                            ess = ess,
                                            plot=T,
                                            time = total_time,
                                            burnin = NA))
      cc = cc+1
      
    }
  }
}

# make lines between any combination of rep in Default and rep in Targeted for 
# rep0 rep1 and rep2 for the ess values
lines = data.frame()
improvement = data.frame() # keep track of the mean improvement

# define the comparisons
comp_from = c("Default", "Intervals", "Default")
comp_to = c("Intervals", "Targeted", "Targeted")
off_from = c(-totOffset, 0, -totOffset)
off_to = c(0, totOffset, totOffset)
plot = c(T, T, F)
v_off = c(1.15, 1.15, 1)   # how far above the connecting segment each number sits

# Midpoint of a segment on a log axis. The arithmetic mean sits well above the drawn
# line when the two values differ by an order of magnitude, which is what pushed the
# numbers into the point clouds; the geometric mean is the visual midpoint, and `lift`
# then raises the text clear of the line by a constant amount on screen.
mid_y <- function(a, b, lift = 1) exp(mean(log(c(a, b)))) * lift
text_addition = c("","","combined:\n")

for (dataset in unique(posterior_combined$dataset)){
  for (header in c("posterior", "likelihood", "prior")){
    val = c()
    val.height = c()
    val.burnin = c()
    val.burnin.height = c()
    for (c in seq(1,length(comp_to))){
      cf = comp_from[c]
      ct = comp_to[c]
      
      from = data_convergence[data_convergence$dataset == dataset & 
                          data_convergence$header == header &
                          data_convergence$name == "combined" &
                          data_convergence$method == cf, ]
      to = data_convergence[data_convergence$dataset == dataset & 
                          data_convergence$header == header &
                          data_convergence$name == "combined" &
                          data_convergence$method == ct, ]
      ess_from = from$ess/from$time*60*60
      ess_to = to$ess/to$time*60*60

      x_val = which(datasets == dataset)
      
      lines = rbind(lines, data.frame(xfrom = x_val+off_from[c], yfrom = ess_from, 
                              xto = x_val+off_to[c], yto = ess_to,
                              dataset = dataset, header = header, 
                              text_addition = text_addition[c],
                              method = cf,
                              plot=plot[c]))
      
      # calculate the average improvement
      # if (c==3){
        improvement = rbind(improvement, data.frame(x=x_val +(off_from[c] +off_to[c])/2, y=mid_y(ess_to, ess_from, v_off[c]), 
                                                    dataset = dataset, header = header, 
                                                    text_addition = text_addition[c],
                                                    improvement = ess_to/ess_from, burnin = ess_to/ess_from,
                                                    method = "Default"))
      # }
    }
  }
}

# reorder facets for header
data_convergence$header <- factor(data_convergence$header, levels = c("posterior", "likelihood", "prior"))
data_convergence$name = paste(data_convergence$name, "runs")
data_convergence$name <- factor(data_convergence$name, levels = c("combined runs", "individual runs"))

improvement$header <- factor(improvement$header, levels = c("posterior", "likelihood", "prior"))
lines$header <- factor(lines$header, levels = c("posterior", "likelihood", "prior"))

# make an additional dataframe that points to the improvement, but only in the posterior for H3N2 HA
explanation = improvement[improvement$header == "posterior" & improvement$dataset == "h3n2 HA \n 1000 samples",]

# ---- in-plot explanation of which number is which ---------------------------
# Previously drawn by hand in Affinity on top of the exported PDF. The three
# comparisons are told apart by their x offset: Default->Targeted sits at the
# column centre (its label is pinned to y = 100 by the geom_label below),
# Default->Intervals at -totOffset/2 and Intervals->Targeted at +totOffset/2.
# One annotation per comparison, each under a different dataset column of the
# posterior row so the arrows do not cross.
ann_kind   <- c(DT = 0, DI = -totOffset/2, IT = totOffset/2)
ann_col    <- c(DT = 1, DI = 2, IT = 3)           # which dataset column to point at
ann_label  <- c(DT = "Default to Targeted",
                DI = "Default to Intervals",
                IT = "Intervals to Targeted")

# Build the "which number is which" annotation for one of the four panels.
#   imp     improvement table for that plot (improvement / burnin_improvement / time_improvement)
#   dt_y    y the Default->Targeted number is pinned to in that plot
#   ytrans  transform the plot applies to imp$y (identity, or seconds->hours)
#   tx, ty  position of each text, in data coordinates (ty absolute, not a multiplier)
#   text_h  the numbers are drawn with vjust = 0, so each occupies [anchor, anchor*text_h].
#           The arrow aims at whichever edge faces the label, so a label below a number
#           points at its underside and one above points at its top, rather than at the
#           anchor regardless of direction, which is what used to make the arrowheads
#           land under or straight through their numbers.
#   pull    fraction of the label->number distance the arrowhead stops short by, so it
#           points at the text instead of striking through it
# Each label appears once, in the posterior row only.
make_annot <- function(imp, dt_y, ytrans = function(y) y, tx, ty,
                       labels = ann_label, text_h = 1.6, pull = 0.24) {
  sub <- imp[imp$header == "posterior", ]
  out <- do.call(rbind, lapply(names(ann_kind), function(k) {
    xt <- ann_col[[k]] + ann_kind[[k]]
    i  <- which.min(abs(sub$x - xt))
    if (!length(i)) return(NULL)
    anchor <- if (k == "DT") dt_y else ytrans(sub$y[i])
    yt <- if (ty[[k]] > anchor * text_h) anchor * text_h else anchor
    # interpolate back toward the label; y is on a log axis, so interpolate in log space
    xend <- xt + (tx[[k]] - xt) * pull
    yend <- 10^(log10(yt) + (log10(ty[[k]]) - log10(yt)) * pull)
    data.frame(header = "posterior", xend = xend, yend = yend,
               x = tx[[k]], y = ty[[k]],
               label = labels[[k]], stringsAsFactors = FALSE)
  }))
  out$header <- factor(out$header, levels = c("posterior", "likelihood", "prior"))
  out
}

# layers shared by all four plots
annot_layers <- function(annot, text_size = 2.5) {
  list(
    geom_curve(data = annot, aes(x = x, y = y, xend = xend, yend = yend),
               curvature = -0.12, linewidth = 0.3, color = "black",
               inherit.aes = FALSE,
               arrow = arrow(length = unit(0.045, "inches"), type = "closed")),
    geom_text(data = annot, aes(x = x, y = y, label = label),
              size = text_size, fontface = "bold", vjust = 0.5, hjust = 0.5,
              inherit.aes = FALSE)
  )
}

annot <- make_annot(improvement, dt_y = 100,
                    tx = c(DT = 1.60, DI = 2.10, IT = 3.75),
                    ty = c(DT = 300,  DI = 1.0,  IT = 1.0))
# improvement = improvement[-which(improvement$header == "posterior" & improvement$dataset == "h3n2 HA \n 1000 samples"),]

# change the names of the datasets to 
x_axis_labels = c("H3N2\nlong term", "H3N2\nshort term", "Influenza B\nlong term","MPXV\n USA", "SARS-CoV-2\nGlobal","WNV\nUSA")
x_axis_labels = c("H3N2\nlong term", "H3N2\nshort term", "Influenza B\nlong term","MPXV\n USA", "WNV\nUSA")

# plot the ESS values
p = ggplot() + 
  annotate("rect",xmin  = 0.5, xmax = 1.5, ymin  = 0, ymax =  Inf, fill  = "grey70", alpha = .3) +
  annotate("rect",xmin  = 2.5, xmax = 3.5, ymin  = 0, ymax =  Inf, fill  = "grey70", alpha = .3) +
  annotate("rect",xmin  = 4.5, xmax = 5.5, ymin  = 0, ymax =  Inf, fill  = "grey70", alpha = .3) +
  geom_point(data=data_convergence[data_convergence$plot & data_convergence$name=="combined runs",], aes(x=x, y=ess/time*60*60, fill=method, size=name), color="black", shape = 21) +
  geom_point(data=data_convergence[data_convergence$plot & data_convergence$name=="individual runs",], aes(x=x, y=ess/time*60*60, fill=method, size=name), color="black", shape = 21) +
  labs(x = "", y = "ESS per hour") +
  facet_grid(header~.) +
  scale_y_log10() +
  theme_minimal() +
  scale_fill_manual(name="operator setup", values=colors) +
  scale_color_manual(name="operator setup",values=colors) +
  geom_segment(data=lines[lines$plot,], aes(x=xfrom, y=yfrom, xend=xto, yend=yto), color="black", size=0.05) +
  scale_x_continuous(breaks = seq(1, length(datasets)), labels=x_axis_labels) +
  scale_size_manual(name="", values=c(3, 1)) +
  geom_label(data = improvement[improvement$text_addition=="",],
             aes(x = x, y = y, label = paste0(round(improvement, 1))),
             size = 3,
             # make bold
             fontface = "bold",
             color = "black",
             fill = NA,    # White background
             label.size = NA,   # Remove label border if desired
             label.padding = unit(0., "lines"),  # Make box as tight as possible
             vjust=0) +
  geom_label(data = improvement[improvement$text_addition!="",],
             aes(x = x, y = 100, label = paste0(round(improvement, 1))),
             size = 3,
             # make bold
             fontface = "bold",
             color = "black",
             fill = NA,    # White background
             label.size = NA,   # Remove label border if desired
             label.padding = unit(0., "lines"),  # Make box as tight as possible
             vjust=0) +
  annot_layers(annot) +
  coord_cartesian(ylim = c(0.25, 500))+
  theme(panel.grid.minor.x = element_blank())+
  # make the major lines wider and grey
  theme(panel.grid.major.x = element_blank())
plot(p)
ggsave("../Figures/convergence_longerruns.pdf", p, width = 8, height = 4)



# calculate the average reduction in burnin using comp_form and comp_to
burnin_improvement = data.frame()
for (dataset in unique(posterior_combined$dataset)){
  for (header in c("posterior", "likelihood", "prior")){
    val = c()
    for (c in seq(1,length(comp_to))){
      cf = comp_from[c]
      ct = comp_to[c]
      
      from = data_convergence[data_convergence$dataset == dataset & 
                          data_convergence$header == header &
                          data_convergence$name == "individual runs" &
                          data_convergence$method == cf & data_convergence$plot, "burnin"]
      to = data_convergence[data_convergence$dataset == dataset & 
                          data_convergence$header == header &
                          data_convergence$name == "individual runs" &
                          data_convergence$method == ct & data_convergence$plot, "burnin"]
      
      avg = c()
      # calculate the ratio for any pair
      for (f in from){
        for (t in to){
          avg = c(avg, log(f/t))
        }
      }
      
      x_val = which(datasets == dataset)

      burnin_improvement = rbind(burnin_improvement, 
                                  data.frame(x=x_val +(off_from[c] +off_to[c])/2, y=mid_y(min(c(from, to)), max(c(from, to)), v_off[c]), 
                                             dataset = dataset, header = header, 
                                             improvement = exp(mean(avg)),
                                             plot=plot[c],
                                             method = cf))
    }
  }
}

burnin_improvement$header <- factor(burnin_improvement$header, levels = c("posterior", "likelihood", "prior"))


# make the same figure for the burnin
p = ggplot(data_convergence[data_convergence$plot,], aes(x=x, y=burnin, fill=method)) + 
  annotate("rect",xmin  = 0.5, xmax = 1.5, ymin  = 0, ymax =  Inf, fill  = "grey70", alpha = .3) +
  annotate("rect",xmin  = 2.5, xmax = 3.5, ymin  = 0, ymax =  Inf, fill  = "grey70", alpha = .3) +
  annotate("rect",xmin  = 4.5, xmax = 5.5, ymin  = 0, ymax =  Inf, fill  = "grey70", alpha = .3) +
  geom_point(aes(color=method), shape = 21) +
  labs(x = "", y = "Number of samples for burnin phase") +
  facet_grid(header~.) +
  scale_y_log10() +
  theme_minimal() +
  scale_fill_manual(values=colors, name="operator setup") +
  scale_color_manual(values=colors, name="operator setup") +
  scale_x_continuous(breaks = seq(1, length(datasets)), labels=x_axis_labels)+
  geom_label(data=burnin_improvement[burnin_improvement$plot,], aes(x=x, y=y, label = paste0(signif(round(improvement,1), digits=2))),size = 3,
              # make bold
              fontface = "bold",
              color = "black",
              fill = NA,    # White background
              label.size = NA,   # Remove label border if desired
              label.padding = unit(0., "lines"),  # Make box as tight as possible
              vjust=0) +
  geom_label(data=burnin_improvement[!burnin_improvement$plot,], aes(x=x, y=10^4, label = paste0(signif(improvement, digits=2))),size = 3,
             # make bold
             fontface = "bold",
             color = "black",
             fill = NA,    # White background
             label.size = NA,   # Remove label border if desired
             label.padding = unit(0., "lines"),  # Make box as tight as possible
             vjust=0) +
  theme(panel.grid.minor.x = element_blank())+
  # make the major lines wider and grey
  theme(panel.grid.major.x = element_blank())


plot(p)
# All three labels live in the headroom above the data, opened up by the ylim below,
# so none of them can land on a point or on another number.
annot_burnin <- make_annot(burnin_improvement, dt_y = 10^4,
                           tx = c(DT = 1.00, DI = 2.60, IT = 4.20),
                           ty = c(DT = 1.2e8, DI = 1.2e8, IT = 1.2e8),
                           labels = c(DT = "Default to Targeted",
                                      DI = "Default to Intervals",
                                      IT = "Intervals to Targeted"))
p <- p + coord_cartesian(ylim = c(5e3, 4e8)) + annot_layers(annot_burnin)
ggsave("../Figures/burnin_longerruns.pdf", p, width = 8, height = 4)





# calculate the average reduction in burnin using comp_form and comp_to
time_improvement = data.frame()
for (dataset in unique(time_to_convergence$dataset)){
  for (header in c("posterior", "likelihood", "prior")){
    val = c()
    for (c in seq(1,length(comp_to))){
      cf = comp_from[c]
      ct = comp_to[c]
      
      from = time_to_convergence[time_to_convergence$dataset == dataset & 
                                   time_to_convergence$header == header &
                                   time_to_convergence$method == cf,]
      to = time_to_convergence[time_to_convergence$dataset == dataset & 
                              time_to_convergence$header == header &
                              time_to_convergence$method == ct,]
      avg = c()
      # calculate the ratio for any pair
      for (f in from$time){
        for (t in to$time){
          avg = c(avg, log(f/t))
        }
      }
      x_val = which(datasets == dataset)
      
      if (any(from$low_ESS) || any(to$low_ESS)){
        # if either is low ESS, set the improvement to 1
        uncertain = "+"
      }
      else{
        uncertain = ""
      }
      
      time_improvement = rbind(time_improvement, 
                                 data.frame(x=x_val +(off_from[c] +off_to[c])/2, y=mid_y(min(c(from$time, to$time)), max(c(from$time, to$time)), v_off[c]), 
                                            dataset = dataset, header = header, 
                                            improvement = exp(mean(avg)),
                                            uncertain = uncertain,
                                            plot=plot[c],
                                            method = cf))
    }
  }
}

time_improvement$header <- factor(time_improvement$header, levels = c("posterior", "likelihood", "prior"))
time_to_convergence$header <- factor(time_to_convergence$header, levels = c("posterior", "likelihood", "prior"))


# plot the time to convergence
p = ggplot() + 
  annotate("rect",xmin  = 0.5, xmax = 1.5, ymin  = 0, ymax =  Inf, fill  = "grey70", alpha = .3) +
  annotate("rect",xmin  = 2.5, xmax = 3.5, ymin  = 0, ymax =  Inf, fill  = "grey70", alpha = .3) +
  annotate("rect",xmin  = 4.5, xmax = 5.5, ymin  = 0, ymax =  Inf, fill  = "grey70", alpha = .3) +
  
  geom_point(data=time_to_convergence, aes(x=x, y=time/60/60, fill=method, color=method, shape=low_ESS)) +
  labs(x = "", y = "Hours to ESS > 100") +
  facet_grid(header~.) +
  scale_shape_manual(values=c(21, 24), name="ESS below threshold") +
  scale_y_log10() +
  theme_minimal() +
  scale_fill_manual(values=colors) +
  scale_color_manual(values=colors) +
  scale_x_continuous(breaks = seq(1, length(datasets)), labels=datasets) +
  geom_label(data=time_improvement[time_improvement$plot,], aes(x=x, y=y/60/60, label = paste0(signif(round(improvement,1), digits=2), uncertain)),size = 2,
             # make bold
             fontface = "bold",
             color = "black",
             fill = NA,    # White background
             label.size = NA,   # Remove label border if desired
             label.padding = unit(0., "lines"),  # Make box as tight as possible
             vjust=0) +
  geom_label(data=time_improvement[!time_improvement$plot,], aes(x=x, y=0.55, label = paste0(signif(improvement, digits=2), uncertain)),size = 2,
             # make bold
             fontface = "bold",
             color = "black",
             fill = NA,    # White background
             label.size = NA,   # Remove label border if desired
             label.padding = unit(0., "lines"),  # Make box as tight as possible
             vjust=0) +
  # remove the minor vertical lines
  theme(panel.grid.minor.x = element_blank())+
  # make the major lines wider and grey
  theme(panel.grid.major.x = element_blank())
  
  # theme(panel.grid.major.x = element_line(size=5, color="grey95"))

plot(p)

annot_time <- make_annot(time_improvement, dt_y = 0.55,
                         ytrans = function(y) y/60/60,
                         tx = c(DT = 1.00, DI = 2.60, IT = 4.20),
                         ty = c(DT = 0.23, DI = 300,  IT = 300))
p <- p + coord_cartesian(ylim = c(0.11, 600)) + annot_layers(annot_time)
ggsave("../Figures/time_to_convergence_longerruns.pdf", p, width = 8, height = 4)




# plot the time to convergence
p = ggplot() + 
  annotate("rect",xmin  = 0.5, xmax = 1.5, ymin  = 0, ymax =  Inf, fill  = "grey70", alpha = .3) +
  annotate("rect",xmin  = 2.5, xmax = 3.5, ymin  = 0, ymax =  Inf, fill  = "grey70", alpha = .3) +
  annotate("rect",xmin  = 4.5, xmax = 5.5, ymin  = 0, ymax =  Inf, fill  = "grey70", alpha = .3) +
  labs(x = "", y = "Hours to posterior ESS > 100") +
  # facet_grid(header~.) +
  scale_shape_manual(values=c(21, 24), name="ESS below threshold") +
  geom_point(data=time_to_convergence[time_to_convergence$header=="posterior",], aes(x=x, y=time/60/60, fill=method, color=method, shape=low_ESS)) +
  scale_y_log10() +
  theme_minimal() +
  scale_fill_manual(values=colors) +
  scale_color_manual(values=colors) +
  scale_x_continuous(breaks = seq(1, length(datasets)), labels=x_axis_labels) +
  geom_label(data=time_improvement[time_improvement$plot & time_improvement$header=="posterior",], aes(x=x, y=y/60/60, label = paste0(signif(round(improvement,1), digits=2), uncertain)),size = 3,
             # make bold
             fontface = "bold",
             color = "black",
             fill = NA,    # White background
             label.size = NA,   # Remove label border if desired
             label.padding = unit(0., "lines"),  # Make box as tight as possible
             vjust=0) +
  geom_label(data=time_improvement[!time_improvement$plot & time_improvement$header=="posterior",], aes(x=x, y=0.55, label = paste0(signif(improvement, digits=2), uncertain)),size = 3,
             # make bold
             fontface = "bold",
             color = "black",
             fill = NA,    # White background
             label.size = NA,   # Remove label border if desired
             label.padding = unit(0., "lines"),  # Make box as tight as possible
             vjust=0) +
  # remove the minor vertical lines
  theme(panel.grid.minor.x = element_blank())+
  # make the major lines wider and grey
  theme(panel.grid.major.x = element_blank())
plot(p)

annot_ptime <- make_annot(time_improvement, dt_y = 0.55,
                          ytrans = function(y) y/60/60,
                          tx = c(DT = 1.00, DI = 2.60, IT = 4.20),
                          ty = c(DT = 0.23, DI = 300,  IT = 300))
p <- p + coord_cartesian(ylim = c(0.11, 600)) + annot_layers(annot_ptime)
ggsave("../Figures/posterior_time_to_convergence_longerruns.pdf", p, width = 8, height = 3)



# 
# 
# posterior$header <- factor(posterior$header, levels = c("posterior", "likelihood", "prior"))
# # plot the convergence of the posterior
# p = ggplot(posterior, aes(x=samples, y=-value, color = method )) + 
#   geom_line(aes(group=interaction(method,rep)), size=0.1) +
#   labs(x = "Samples", y = "Traces after 1% burnin") +
#   facet_wrap(header~dataset, scales = "free_y") +
#   theme_minimal() +
#   scale_color_OkabeIto() +
#   # scale_x_log10() +
#   # make log scale onthe y axis, but for negative values
#   scale_y_log10()+
#   # flip the y axis
#   scale_y_reverse() 
# plot(p)
# 
# ggsave("traces_longerruns.png", p, width = 8, height = 7)
# p = ggplot(posterior[posterior$method=="Targeted" & posterior$dataset=="h3n2 5000 samples",], aes(x=samples, y=-value, color = method )) + 
#   geom_line(aes(group=interaction(method,rep)), size=0.1) +
#   labs(x = "Samples", y = "Traces after 1% burnin") +
#   facet_wrap(header~rep, scales = "free_y") +
#   theme_minimal() +
#   scale_color_manual(values=colors) +
#   # scale_x_log10() +
#   # make log scale onthe y axis, but for negative values
#   scale_y_log10()+
#   # flip the y axis
#   scale_y_reverse() 
# plot(p)
# 
# 
# posterior_combined$header <- factor(posterior_combined$header, levels = c("posterior", "likelihood", "prior"))
# 
# # make a density plot of the combined posterior
# p = ggplot(posterior_combined, aes(x=value, color = method, fill=method)) + 
#   geom_density(size=1, alpha=0.5) +
#   labs(x = "Posterior density", y = "Density") +
#   facet_wrap(header~dataset, scales = "free") +
#   theme_minimal() +
#   scale_color_OkabeIto()+
#   scale_fill_OkabeIto()
# plot(p)
# 
# # compute the ks distance for dfferent sample numbers between 
# ks_dist = data.frame()
# for (dataset in unique(posterior_combined$dataset)){
#   for (header in c("posterior", "likelihood", "prior")){
#     # get the values for the samples
#     values = posterior_combined[posterior_combined$dataset == dataset & 
#                                 posterior_combined$header == header &
#                                   posterior_combined$method == "Targeted"  , "value"]
#     values_default = posterior_combined[posterior_combined$dataset == dataset & 
#                                         posterior_combined$header == header & 
#                                         posterior_combined$method == "Default", "value"]
#     
#     min_vals = min(length(values), length(values_default))
#     x_vals = round(exp(seq(log(0.1*min_vals), log(min_vals), length.out=100)))
#     # calculate the ks_distance between values and values_default
#     for (x in x_vals){
#       ks = ks.test(values[1:x], values_default[1:x])
#       ks_dist = rbind(ks_dist, data.frame(dataset = dataset, header = header, x = x, ks = ks$statistic))
#     }
#   }
# }
# 
# # make a density plot of the combined posterior
# p = ggplot(ks_dist, aes(x=x, y=ks)) + 
#   geom_line(size=1) +
#   labs(x = "Posterior density", y = "Density") +
#   facet_wrap(header~dataset) +
#   scale_y_log10() +
#   theme_minimal()
# plot(p)
# 
# 
