## Figures of the first version of the paper: extremal coefficients and simulation study.
##   Rscript code/legacy/plots.R        -> figures/legacy/
rm(list=ls())
library(ggplot2)
library(parallel)
library(gridExtra)
library(directlabels)
library(Rfast)
library(RColorBrewer)
library(mev)
library(ggpubr)
library(tidyr)
source("code/legacy/simulation.R")
source("code/legacy/exponent_functions.R")
source("code/legacy/likelihood_inference.R")
set.seed(1)
para.alpha = rbind(c(1,0,0),c(1,-1,-2),c(1,-1,1)) ## slant parameter for skewed norm model ##
d = 32
coord = as.matrix(expand.grid(1:d,1:d))
diff.vector <- cbind(as.vector(outer(coord[,1],coord[,1],'-')),as.vector(outer(coord[,2],coord[,2],'-'))) 
diff.mat <- matrix(apply(diff.vector, 1, function(x) sqrt(sum(x^2))), ncol=nrow(coord))

basis.list <- list()
centers <- rbind(c(0.25,0.25),c(0.25,0.25),c(0.75,0.75))*d
idx.centers <- apply(centers,1,function(x){which.min(apply(coord,1,function(y){sum((x-y)^2)}))})
basis <- sapply(idx.centers,function(x){y=dnorm(diff.mat[x,],mean=0,sd=d*2);y=y-mean(y);y/sqrt(sum(y^2))})
basis[,1] = rep(0,d^2);basis[1:floor(d^2/2),1] = 0.1; basis[(d^2-floor(d^2/2)+1):d^2,1] = -0.1
basis.list[[1]] <- basis    

idx = floor(matrix(seq(1,nrow(coord),length.out=6),ncol=2,3))
basis <- sapply(1:(ncol(para.alpha)),function(x){y <- rep(0,nrow(coord));y[idx[x,]] <- c(-2,2);y})
basis[,1] = rep(0,d^2);basis[1:floor(d^2/2),1] = 0.1; basis[(d^2-floor(d^2/2)+1):d^2,1] = -0.1
basis.list[[2]] <- basis

all.pairs = combn(1:nrow(coord),2)
all.pairs.list = split(all.pairs,col(all.pairs))

#sigma = cov.func(diff.mat,c(8,1.5))
sigma = vario.func(coord,c(4,1))
par.list.1 = apply(para.alpha,1,function(x){alpha2delta(list(sigma,alpha.func(par=x,b.mat=basis.list[[1]])))})
par.list.2 = apply(para.alpha,1,function(x){alpha2delta(list(sigma,alpha.func(par=x,b.mat=basis.list[[2]])))})

fig.dir = "figures/legacy"

## plot the extremal coefficients map##
data = NULL
coord.center = matrix(NA,2,2)
for(idx in 1:2){
    idx.center = rbind(c(11,11),c(25,16))[idx,]
    idx.center = which.min(abs(coord[,1] - idx.center[1]) + abs(coord[,2] - idx.center[2]))
    ind.idx.center = all.pairs[1,] == idx.center |  all.pairs[2,] == idx.center
    idx2 = apply(all.pairs[,ind.idx.center],2,function(x){x[x!=idx.center]})
    coord.center[idx,] = coord[idx.center,]
    for(idx.case in 1:length(par.list.1)){
        true.ext.coef <- unlist(mclapply(all.pairs.list[ind.idx.center],true_extcoef,par=par.list.1[[idx.case]],model="logskew1",mc.cores=5,mc.set.seed = FALSE))
        data <- rbind(data,data.frame( x = coord[idx2,1],
                        y = coord[idx2,2],
                        z = true.ext.coef,idx.case=paste0("b[1]==",para.alpha[idx.case,2],"~b[2]==",para.alpha[idx.case,3]),idx.center=idx))
        true.ext.coef <- unlist(mclapply(all.pairs.list[ind.idx.center],true_extcoef,par=par.list.2[[idx.case]],model="logskew1",mc.cores=5,mc.set.seed = FALSE))

        if(idx.case == 1 ){
            true.ext.coef <- unlist(mclapply(all.pairs.list[ind.idx.center],true_extcoef,par=list(par.list.1[[1]][[1]],rep(0,nrow(coord))),model="logskew1",mc.cores=5,mc.set.seed = FALSE))
            data <- rbind(data,data.frame( x = coord[idx2,1],
                            y = coord[idx2,2],
                            z = true.ext.coef,idx.case="Brown-Resnick",idx.center=idx))
        }
    }
}

loc.df = data.frame(x = coord[idx.centers,][-1,1], y = coord[idx.centers,][-1,2],z=NA)
brks = round(quantile(data$z,probs=seq(0.001,0.999,length.out=5)),4)
data1 = subset(data,idx.center==1)
labels = unique(data$idx.case)[c(2,1,3,4)]
data1$idx.case = factor(data1$idx.case,levels=labels,labels=labels)
levels(data1$idx.case)
p1 <- ggplot(data1, aes(x = x, y = y, z = z))  + 
        geom_tile(aes(fill = z)) + 
        facet_wrap(~ idx.case, labeller = label_parsed) +
        scale_fill_distiller(palette = "RdBu") +
        geom_contour(colour = "black", breaks = brks) + 
        geom_dl(aes(label = sprintf("%.2f",..level..)), method = "bottom.pieces", breaks = brks, stat = "contour") + 
        geom_point(data=loc.df,aes(x=x,y=y),size=2,fill="black") +
        theme(axis.text = element_text(size = 12), 
              strip.text = element_text(size = 16),
              axis.title.x = element_text(size = 16), 
              axis.title.y = element_text(size = 16), 
              plot.title = element_text(hjust = 0.5, size = 16),
              legend.title = element_text(size = 16)) + 
        coord_fixed() + 
        labs(x = expression(s[1]), y = expression(s[2]), fill = expression(theta[2])) +
        # Add a star to the center of the grid
        geom_text(aes(x = coord.center[1,1], y = coord.center[1,2], label = "*"), size = 10, color = "red", vjust = 0.8, hjust = 0.5)
p1

data2 = subset(data,idx.center==2)
data2$idx.case = factor(data2$idx.case,levels=labels,labels=labels)
p2 <- ggplot(data2, aes(x = x, y = y,z=z))  + 
        geom_tile(aes(fill=z)) + facet_wrap(~ idx.case,labeller=label_parsed) +
        scale_fill_distiller(palette="RdBu") +
        geom_contour(colour="black",breaks=brks) + 
        geom_dl(aes(label=sprintf("%.2f",..level..)),method="bottom.pieces",breaks=brks, 
                stat="contour") + 
        geom_point(data=loc.df,aes(x=x,y=y),size=2,fill="black") +
        theme(axis.text = element_text(size=12), 
                            strip.text = element_text(size = 16),
                            axis.title.x = element_text(size=16), 
                            axis.title.y = element_text(size=16), 
                            plot.title = element_text(hjust = 0.5,size=16),legend.title = element_text(size=16)) + coord_fixed() + 
        labs(x = expression(s[1]), y = expression(s[2]),fill=expression(theta[2])) + 
        geom_text(aes(x = coord.center[2,1], y = coord.center[2,2], label = "*"), size = 10, color = "red", vjust = 0.8, hjust = 0.5)
p2

pdf(file.path(fig.dir, "extcoef_final_logskew.pdf"),width=4*4-1,height=4*2-1,onefile=TRUE)
grid.arrange(grobs=list(p1,p2),ncol=2)
dev.off()

p.list = list()
sigma.22.vec = c(1,5,10)
for(i in 1:length(sigma.22.vec)){
    sigma.22 = sigma.22.vec[i]
    rho = seq(0,0.999,length.out=100)*sigma.22
    BR.values = unlist(lapply(rho,function(x){V_bi_logskew(c(1,1),list(matrix(c(sigma.22,x,x,sigma.22),2,2),c(0,0)))}))
    alpha = seq(0,5,length.out=100)
    para.grid = as.matrix(expand.grid(alpha,rho))
    values <- lapply(split(para.grid,row(para.grid)),function(x){par.list = alpha2delta(list(matrix(c(sigma.22,x[2],x[2],sigma.22),2,2),alpha=c(x[1],-x[1])));V_bi_logskew(c(1,1),par.list)})
    data = data.frame(x=para.grid[,1],y=para.grid[,2],z=unlist(values))
    data2 = data.frame(x=0,y=para.grid[,2],z=BR.values)

    brks = round(quantile(data$z,probs=seq(0.01,0.99,length.out=4)),2)

    p.list[[i]] <- ggplot(data, aes(x = x, y = y, z=z))  + 
        geom_tile(aes(fill=z)) +
        scale_fill_distiller(palette="RdBu",limits=c(1,2)) +
        geom_contour(colour="black",breaks=brks) + 
        geom_dl(aes(label=sprintf("%.2f",..level..)), breaks=brks,stat="contour",method=list(dl.trans(x = max(0.01,x),y=max(0.01,y)), "smart.grid")) + 
        labs(title=bquote(~sigma[22]==.(sigma.22)),x=expression(eta[1]),y=expression(sigma[12]),fill=expression(theta[2])) +
        theme(axis.text = element_text(size=10), 
                        strip.text = element_text(size = 14),
                        axis.title.x = element_text(size=14), 
                        axis.title.y = element_text(size=14), 
                        plot.title = element_text(hjust = 0.5,size=14),legend.title = element_text(size=14),legend.position = "none")            
}

p.list[[length(sigma.22.vec)+1]] <- as_ggplot(get_legend(p.list[[1]]+theme(legend.position = "right")))

pdf(file.path(fig.dir, "bivariate_extcoef_rho_alpha.pdf"),width=10,height = 3,onefile = TRUE)
grid.arrange(grobs=p.list,nrow=1,widths=c(rep(5,length(sigma.22.vec)),1))
dev.off()

#val.mat = matrix(unlist(values),ncol=length(alpha),byrow=TRUE)

## plot the true extremal coef for the truncated extremal t model ##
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

pdf(file.path(fig.dir, "bivariate_extcoef_truncT.pdf"),width=10,height = 3,onefile = TRUE)
p
dev.off()

## plot the boxplot for the simulation study ## 
load("data/legacy/simulation_study_logskew_results_vario_100_new.RData",e1<-new.env())
data = cbind(1,rep(1:nrow(e1$par.skew.normal),times=sapply(e1$est.mat.list[[1]],nrow)),1,do.call(rbind,e1$est.mat.list[[1]]))

data = as.data.frame(data);names(data) = c("thres","id","type","hat(lambda)","hat(vartheta)","hat(b)[1]","hat(b)[2]")
str(data)

# Reshape the data to a long format
data_long <- pivot_longer(data, -c(thres, id, type), names_to = "variable", values_to = "value")
#data_long$facet = paste0("Spline~Type==", data_long$type,"~~",data_long$variable)
data_long$facet = paste0(data_long$variable)
data_long$facet = factor(data_long$facet)
par.skew.normal = as.data.frame(e1$par.skew.normal)
colnames(par.skew.normal) = c("hat(lambda)","hat(vartheta)","hat(b)[1]","hat(b)[2]")
par.skew.normal$id = 1:nrow(par.skew.normal)

par.skew.normal$type = 1
par.skew.normal$thres = 1



par.skew.normal_long <- pivot_longer(par.skew.normal, -c(id,type,thres), names_to = "variable", values_to = "value")
levels=levels(data_long$facet)[c(3,4,1,2,7,8,5,6)]

par.skew.normal_long$facet = factor(paste0(par.skew.normal_long$variable),levels=levels)

p <- ggplot(data_long, aes(x = factor(id), y = value)) +
  geom_violin(position = position_dodge(width=1),draw_quantiles = c(0.975,0.5,0.025),width=1.5) + 
  geom_point(data=par.skew.normal_long,aes(x=factor(id),y=value),color="black",size=1,position=position_dodge(width = 1)) +
  facet_wrap(~ facet, scales = "free",nrow=2,ncol=2,labeller = label_parsed) +
    labs(x = "Cases",
            y = "Value") + 
  theme(axis.text = element_text(size = 14),
        axis.title.x = element_text(size = 16),
        strip.text = element_text(size = 16),
        axis.title.y = element_text(size = 16),
        plot.title = element_text(hjust = 0.5, size = 16),
        legend.title = element_text(size = 16))
p
pdf(file.path(fig.dir, "simulation_est_boxplots_final.pdf"),width=10,height=6,onefile=TRUE)
p
dev.off()


load("data/legacy/simulation_study_logskew_results_vario_30_BR.RData",e1<-new.env())
load("data/legacy/simulation_study_logskew_results_vario_30_BR_comp.RData",e2<-new.env())
data1 = cbind(rep(1:nrow(e1$par.skew.normal),times=sapply(e1$est.mat.list,nrow)),1,do.call(rbind,e1$est.mat.list))
data1 = as.matrix(data1)
data2 = cbind(rep(1:nrow(e2$par.skew.normal),times=sapply(e2$est.mat.list[[1]],nrow)),2,do.call(rbind,e2$est.mat.list[[1]]))
data = rbind(data1,data2)
data = as.data.frame(data);names(data) = c("id","type","hat(lambda)","hat(vartheta)","hat(b)[1]","hat(b)[2]")
data = data[,1:4]
str(data)

# Reshape the data to a long format
data_long <- pivot_longer(data, -c(id, type), names_to = "variable", values_to = "value")
data_long$facet = factor(data_long$variable)
par.skew.normal = as.data.frame(e1$par.skew.normal[,1:2])
colnames(par.skew.normal) = c("hat(lambda)","hat(vartheta)")
par.skew.normal$id = 1:nrow(par.skew.normal)
par.skew.normal = rbind(par.skew.normal,par.skew.normal)
par.skew.normal$type = rep(1:2,each=nrow(par.skew.normal)/2)
par.skew.normal_long <- pivot_longer(par.skew.normal, -c(id,type), names_to = "variable", values_to = "value")
par.skew.normal_long$facet = factor(par.skew.normal_long$variable)

rel_bias_1 <- rel_bias_2 <- matrix(NA,nrow=6,ncol=2)
for(idx in 1:6){
    data_sub_1 = subset(data,id==idx & type==1)
    data_sub_2 = subset(data,id==idx & type==2)
    rel_bias_1[idx,] <- c(mean(data_sub_1[,3]-par.skew.normal[idx,1])/par.skew.normal[idx,1],mean(data_sub_1[,4]-par.skew.normal[idx,2])/par.skew.normal[idx,2])
    rel_bias_2[idx,] <- c(mean(data_sub_2[,3]-par.skew.normal[idx,1])/par.skew.normal[idx,1],mean(data_sub_2[,4]-par.skew.normal[idx,2])/par.skew.normal[idx,2])
}

p <- ggplot(data_long, aes(x = factor(id), y = value,fill=factor(type,labels=c("Angular","Composite")))) +
  geom_violin(position = position_dodge(width=1),draw_quantiles = c(0.975,0.5,0.025),width=1.5) + 
  #geom_boxplot(position = position_dodge(width=0.75),width=0.4, color="grey", alpha=1) +
  geom_point(data=par.skew.normal_long,aes(x=factor(id),y=value),color="black",size=1,
  position=position_dodge(width = 1)) +
  facet_wrap(~ facet, scales = "free",ncol=2,nrow=1,labeller = label_parsed) +
  labs(x = "Cases",
       y = "Value")  + 
  theme(axis.text = element_text(size = 14),
        strip.text = element_text(size = 16),
        axis.title.x = element_text(size = 16),
        axis.title.y = element_text(size = 16),
        plot.title = element_text(hjust = 0.5, size = 16),
        legend.title = element_text(size = 16),legend.position = "none")

pdf(file.path(fig.dir, "simulation_est_boxplots_final_BR_30.pdf"),width=5*2,height=4,onefile=TRUE)
p
dev.off()

## plot the boxplot for the simulation study:composite for skewedBR ##
load("data/legacy/simulation_comp_results.RData",e<-new.env())

colnames(e$data.est)[1:5] <- c("hat(lambda)","hat(vartheta)","hat(b)[0]","hat(b)[1]","hat(b)[2]")
data_long <- pivot_longer(e$data.est[,-3], -c(method,step,case), names_to = "variable", values_to = "value")
data_long$variable = factor(data_long$variable,levels=names(e$data.est)[c(1,2,4,5)])
names(e$par.skew.normal) <- names(e$data.est)[c(1,2,4,5)]

e$par.skew.normal = do.call(rbind,replicate(4,e$par.skew.normal,simplify = FALSE))
tmp = expand.grid(method=unique(e$data.est$method),step=unique(e$data.est$step),case=unique(e$data.est$case))
e$par.skew.normal = cbind(e$par.skew.normal[tmp$case,],tmp)
colnames(e$par.skew.normal) <- colnames(e$data.est[,-3])

par.skew.normal_long <- pivot_longer(e$par.skew.normal, -c(method,step,case), names_to = "variable", values_to = "value")
par.skew.normal_long$variable <- factor(par.skew.normal_long$variable,levels=names(e$data.est)[c(1,2,4,5)])
p <- ggplot(subset(data_long,case==1 & step==2), aes(x = factor(step), y = value,fill=factor(method,labels=c("Angular","Composite")))) +
  geom_violin(position = position_dodge(width=1),draw_quantiles = c(0.975,0.5,0.025),width=1.5) + 
  geom_point(data=subset(par.skew.normal_long,case==1 & step==2),aes(x=factor(step),y=value),color="black",size=2, position=position_dodge(width = 1)) +
  facet_wrap(~variable, scales = "free",ncol=4,nrow=1,labeller = label_parsed) +
  labs(x = "Step",
       y = "Value")  + 
  theme(axis.text = element_text(size = 14),
        strip.text = element_text(size = 16),
        axis.title.x = element_blank(),
        axis.text.x = element_blank(),
        axis.title.y = element_text(size = 16),
        plot.title = element_text(hjust = 0.5, size = 16),
        legend.title = element_text(size = 16),legend.position = "none")
p

pdf(file.path(fig.dir, "simulation_est_boxplots_final_skewBR_comp.pdf"),width=3*4,height=4,onefile=TRUE)
show(p)
dev.off()

## plot the boxplot for the simulation study:composite for truncated-T ##
load("data/legacy/simulation_study_truncT_results_final_2000.RData",e1<-new.env())
data = cbind(rep(1:nrow(e1$par.truncT),times=sapply(e1$est.mat.list[[1]],nrow)),1,do.call(rbind,e1$est.mat.list[[1]]))
data = rbind(data,cbind(rep(1:nrow(e1$par.truncT),times=sapply(e1$est.mat.list[[2]],nrow)),2,do.call(rbind,e1$est.mat.list[[2]])))
data = rbind(data,cbind(rep(1:nrow(e1$par.truncT),times=sapply(e1$est.mat.list[[3]],nrow)),3,do.call(rbind,e1$est.mat.list[[3]])))
data = as.data.frame(data);names(data) = c("id","thres","hat(lambda)","hat(vartheta)","hat(nu)")
data = subset(data[,1:4],id %in% 1:2)
str(data)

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
  #geom_boxplot(position = position_dodge(width=0.75),width=0.4, color="grey", alpha=1) +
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

pdf(file.path(fig.dir, "simulation_est_boxplots_final_truncT.pdf"),width=5*2,height=4,onefile=TRUE)
p
dev.off()
