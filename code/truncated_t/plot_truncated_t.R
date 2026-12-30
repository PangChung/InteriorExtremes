## Figures of the truncated extremal-t model:
##   figures/paper/bivariate_extcoef_truncT.pdf                  Figure 1(b): theta_2 against rho, truncated and standard extremal-t
##   figures/paper/simulation_est_boxplots_final_truncT.pdf      Figure 5: max-stable data, spectral likelihood with three thresholds
##   figures/paper/simulation_pareto_violin_truncT_5.pdf         Supplement: r_0- (pages 1, 2) and r_3-Pareto data (pages 3, 4), score
##                                                               matching (red) and spectral likelihood (blue)
## The estimates (simulation_studies.R, simulation_study_pareto_truncT.R) are stored in results/truncated_t_maxstable.rds and results/truncated_t_pareto.csv.
##   Rscript code/truncated_t/plot_truncated_t.R
suppressMessages({ library(ggplot2); library(tidyr) })
source("code/truncated_t/exponent_functions.R")                          # V_truncT
fig.dir = "figures/paper"; dir.create(fig.dir, showWarnings = FALSE, recursive = TRUE)
set.seed(1)

## ---- extremal coefficient ----
sigma.22 = 1
df = c(2,5,10)
rho = seq(0,sigma.22-0.001,length.out=200)
data = NULL
for(i in 1:length(df)){
    par.truncT.list = lapply(rho,function(x){list(matrix(c(sigma.22,x,x,sigma.22),2,2),df[i])})
    true.ext.truncT <- unlist(lapply(par.truncT.list,V_truncT,x=c(1,1)))
    true.ext.t <- unlist(lapply(1:length(par.truncT.list),function(id) mev::expme(z=rep(1,2),par=list(Sigma=par.truncT.list[[id]][[1]],df=par.truncT.list[[id]][[2]]),model="xstud") ))
    data = rbind(data,data.frame(x=rho,truncT=true.ext.truncT,extT = true.ext.t,df=df[i]))
}
new_labels <- paste0("nu==",df)
data$df <- factor(data$df,labels=new_labels)
p <- ggplot(data) + geom_line(aes(x=x,y=truncT,color="Truncated extremal-t"),linewidth=1) + 
geom_line(aes(x=x,y=extT,color="Extremal-t"),linewidth=1) + coord_cartesian(ylim = c(1, 2)) + geom_hline(yintercept=c(1,2),linetype="dashed") +
facet_wrap(~df,labeller =label_parsed) + theme(legend.position = "none") + labs(x=expression(rho),y=expression(theta[2]),color=" ") +
theme(axis.text = element_text(size=10), 
            strip.text = element_text(size = 14), 
            axis.title.x = element_text(size=14), 
            axis.title.y = element_text(size=14), 
            plot.title = element_text(hjust = 0.5,size=14),legend.title = element_text(size=14),legend.text = element_text(size=14))
ggsave(file.path(fig.dir, "bivariate_extcoef_truncT.pdf"), p, width = 10, height = 3)

## ---- max-stable data: thresholds 98%, 95% and 90% ----
e1 = readRDS("results/truncated_t_maxstable.rds")
data = cbind(rep(1:nrow(e1$par.truncT),times=sapply(e1$est.mat.list[[1]],nrow)),1,do.call(rbind,e1$est.mat.list[[1]]))
data = rbind(data,cbind(rep(1:nrow(e1$par.truncT),times=sapply(e1$est.mat.list[[2]],nrow)),2,do.call(rbind,e1$est.mat.list[[2]])))
data = rbind(data,cbind(rep(1:nrow(e1$par.truncT),times=sapply(e1$est.mat.list[[3]],nrow)),3,do.call(rbind,e1$est.mat.list[[3]])))
data = as.data.frame(data);names(data) = c("id","thres","hat(lambda)","hat(vartheta)","hat(nu)")
data = subset(data[,1:4],id %in% 1:2)

# Reshape the data to a long format
data_long <- pivot_longer(data, -c(id, thres), names_to = "variable", values_to = "value")
data_long$facet = factor(data_long$variable)
par.truncT = as.data.frame(e1$par.truncT[1:2,1:2])
colnames(par.truncT) = c("hat(lambda)","hat(vartheta)")
par.truncT$id = 1:nrow(par.truncT)
par.truncT = rbind(par.truncT,par.truncT,par.truncT)
par.truncT$thres = rep(1:3,each=nrow(par.truncT)/3)
par.truncT_long <- pivot_longer(par.truncT, -c(id,thres), names_to = "variable", values_to = "value")
par.truncT_long$facet = factor(par.truncT_long$variable)

p <- ggplot(data_long, aes(x = factor(id), y = value,fill=factor(thres,labels=c("98%","95%","90%")))) +
  geom_violin(position = position_dodge(width=1),draw_quantiles = c(0.975,0.5,0.025),width=1.5) + 
  geom_point(data=par.truncT_long,aes(x=factor(id),y=value),color="black",size=1,
  position=position_dodge(width = 1)) +
  facet_wrap(~ facet, scales = "free",ncol=2,nrow=1,labeller = label_parsed) +
  labs(x = "Cases",
       y = "Value") + 
  theme(axis.text = element_text(size = 14),
        strip.text = element_text(size = 16),
        axis.title.x = element_text(size = 16),
        axis.title.y = element_text(size = 16),
        plot.title = element_text(hjust = 0.5, size = 16),
        legend.title = element_text(size = 16),legend.position = "none")
ggsave(file.path(fig.dir, "simulation_est_boxplots_final_truncT.pdf"), p, width = 10, height = 4)

## ---- r-Pareto data: one page per risk functional and parameter ----
E = read.csv("results/truncated_t_pareto.csv"); E$method = factor(E$method, c("score", "spectral"), c("Score", "Spectral"))
truth = unique(E[, c("case", "true.lambda", "true.vartheta")]); truth = rbind(cbind(truth, method = "Score"), cbind(truth, method = "Spectral"))
pdf(file.path(fig.dir, "simulation_pareto_violin_truncT_5.pdf"), width = 14, height = 5, onefile = TRUE)
for(xi in c(1, 3)) for(v in c("lambda", "vartheta")){ f = if(v == "lambda") log else identity
    D1 = E[E$p == xi, ]; D1$y = f(D1[[v]]); T1 = truth; T1$y = f(T1[[paste0("true.", v)]])
    print(ggplot(D1, aes(x = factor(case), y = y, fill = method)) + geom_violin(position = position_dodge(width = 1), draw_quantiles = c(0.975, 0.5, 0.025), width = 1.5) +
        geom_point(data = T1, aes(x = factor(case), y = y), color = "black", size = 1, position = position_dodge(width = 1)) +
        labs(x = "Cases", y = if(v == "lambda") expression(log(hat(lambda))) else expression(hat(vartheta)), fill = "Method") +
        theme(axis.text = element_text(size = 14), axis.title.x = element_text(size = 16), axis.title.y = element_text(size = 16), legend.position = "none")) }
invisible(dev.off())
