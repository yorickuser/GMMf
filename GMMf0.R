#### Program for grouping samples based on their distance matrix
#### written by Hiroshi C. Ito 2025.06.28 


erpr1 <- function(z,ci,cidu,i,j){
      ##      pp11=(z[ci==i,cidu==i,drop=F]);
          pp11=(z[ci==i,,drop=F]);
        pp12=(z[ci==i,cidu==j,drop=F]);
        
    ##        pp22=(z[ci==j,cidu==j,drop=F]);
            pp22=(z[ci==j,,drop=F]);
        pp21=(z[ci==j,cidu==i,drop=F]);
        
        
        er1=sum(pp12)/(sum(pp11)+sum(pp12));
        er2=sum(pp21)/(sum(pp21)+sum(pp22));
        er=max(c(er1,er2));
        return(er);
        
        
}

gfuse <- function(z,cid,cidu){
    ##.ee.append("gfuse",environment());
    ncid=length(cidu);
    cid1=cid;
    csame=matrix(rep(0,ncid*ncid),nrow=ncid);
    for(ii in 1:(ncid-1)){
            i=cidu[ii];
            for(jj in (ii+1):ncid){
                j=cidu[jj];
                if(i!=j){
                    
                    ##er1=erpr(mod1,cidu,i,j);
                    er1=erpr1(z,cid,cidu,i,j);
                    
                    if(er1 > edge_valley){
                        print(paste("combination:",i,j));
                        print("combine!!!!");
                        csame[i,j]=1;
                        csame[j,i]=1;
                        ##cid1[cid==j]=i;
                        print(sprintf("Error prob:%2.2f [percent]",er1*100));
                    }
                    
                    
                }
            }
        }
        
        
        cid1u=cidu;    
        for(i in 1:(length(cidu)-1)){
            for(j in (i+1):length(cidu)){
                if(csame[i,j]==1){
                    ##cid1u[j]=cid1u[i];
                    cid1u[cidu==cidu[j]]=cid1u[i];
                    cid1[cid==cidu[j]]=cid1u[i];
                }
            }
            
        }
        return(list(cid1=cid1,cid1u=cid1u,csame=csame));   
}
    

do_mclust <- function(dis1,pid1,flag_show=FALSE,edge_valley=0.05,kdim=10){
        ##     .ee.append("do_mclust",environment());
        
        X=cmdscale(dis1,k= kdim);
        if(flag_show){
            dev.set(win_main);clPairs(X);
        }
        
        BIC = mclustBIC(X, G=1:20);
        
        mod1 = Mclust(X, x = BIC);
        
        if(flag_show){
            summary(BIC);
            summary(mod1);
            
            dev.hold();plot(mod1, what = "classification");dev.flush();
        }
        
        
        cid=as.numeric(mod1$classification);
        cidu=sort(unique(cid));
        ncid=length(cidu);
        z=mod1$z;
        
        
        
        print(paste(ncid," groups identified!!"));
        
        
        if(ncid>1){
            
            
            gf=gfuse(z,cid,cidu);
            for(k in 1:50){
                cat("Trying",k,"th group fusion..\n");
                gf1=gfuse(z,gf$cid1,gf$cid1u);
                if(sum(gf1$csame)==0){
                    cat("Fusion ended at", k, "th step\n");
                    break;
                }
                gf=gf1;
            }
            
            print(cidu);
            print(gf$cid1u);
            
            cid1=gf$cid1;
            cid1u=gf$cid1u;
            csame=gf$csame;
            
            cid1u1=sort(unique(cid1u));
            cid2=match(cid1,cid1u1);
            cid2u=sort(unique(cid2));
            
        }else{
            cid2=cid;
            cid1=cid;
            cid1u=sort(unique(cid1));
            cid2u=sort(unique(cid2));
            
            csame=NULL;
        }
        
        
    ngroup=length(cid2u);
    return(list(cid2=cid2,cidu=cidu,cid1u=cid1u,mod=mod1,cid=cid,cid1=cid1,csame=csame,cid2u=cid2u,dist=dis1,ngroup=ngroup));
}
    




