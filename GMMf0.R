#### Program for grouping samples based on their distance matrix
#### written by Hiroshi C. Ito 2025.06.28 


select_model <- function(dis,method="AIC",rho=1.0,both_side=0){
        eig0=cmdscale(dis,k=2,eig=T)$eig;
        neig=length(eig0);
        m4=0;
        if(both_side == -1)m4=mean(eig0);
        ##lis4=(as.integer(neig*0.25)):(as.integer(neig*0.75));
        ##m4=mean(eig0[lis4]);
        
        lis0= 1:neig;
            
        if(both_side!=0){
            lis0=order(-abs(eig0-m4));
        }
        
        eig=eig0[lis0];
        AICs=rep(0,neig%/%2);
        BICs=AICs;
              
      
        for(i in 1:length(AICs)){

            buf=eig[(i):neig];
            sd0=sd(buf);
            m0=mean(buf);
            nb=length(buf);

            pr <- function(x){
                v=dnorm(x,m0,sd0)*nb/neig;
                                
                if(rho>0){                
                    pp=neig*(exp(2.0)-1)*exp(-qnorm(rho/neig,lower.tail=FALSE)^2/2);
                    if(i>1)v=v+(1/neig)*sum(dnorm(x,eig[1:(i-1)],sd0/(pp)))
                }else{ 
                    if(i>1)v=v+(1/neig)*sum(dnorm(x,eig[1:(i-1)],(max(buf)-min(buf))/(nb-1)))
                }
                
                return(v);
            }

            l=0;
            for(k in 1:length(eig))l=l+log(pr(eig[k]));
            
            BICs[i]=-2*l+log(neig)+(i)*log(neig)*(i>1);
            AICs[i]=-2*l+2*2 + 2*(i-1);

            val=AICs;
            if(method=="BIC")val=BICs;
        }
        
        
        dd=seq(1,length(val))-1;
        
        eig_sign=sign(eig-m4);
        if(both_side==0)eig_sign=eig_sign*0+1;

        minAIC=min(val[eig_sign[1:length(val)]>0]);
        dimAICmin0=dd[which.min((val-minAIC)^2)];
        dimAICmin=dimAICmin0-sum(eig_sign[1:dimAICmin0]<0);

        return(list(value=val,d=dd,AICs=AICs,BICs=BICs,dimAICmin=dimAICmin,dimAICmin0=dimAICmin0,eig_sign=eig_sign,minAIC=minAIC,eig=eig0));
}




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
    




