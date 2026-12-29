#private = self[[".__enclos_env__"]]$private
#random_identifier = "\\.rand\\."  ## this identifies random variables;



getPvals<-function(df7){
  df5_ = df7 |> unite(family_gene_data_pheno, family, gene, dataset, pheno,remove=FALSE,sep="___")
  fgd = unique(df5_$family_gene_data); names(fgd) = fgd;
  res_df = .merge1_new(lapply(fgd, function(fgd1){
    df1 = subset(df5_, family_gene_data_pheno==fgd1)
    model=glm("value ~y", data=df1)
    co <- coef(summary(model))
   
    pv   <- if(nrow(co)<2) NA else sprintf("%5.3g", co[2, ncol(co)])
    beta <- if(nrow(co)<2) 0 else sprintf("%5.3g", co[2, "Estimate"])
    yl= sort(unique(df1$y))
    
   # print(df1$y)
    data.frame(list(pv=pv, beta=beta,
                    pheno_data = df1$pheno_data[[1]], 
                    pheno = df1$pheno[[1]], 
                    y = max(yl), value =median(df1$value,na.rm=TRUE),
                    family = df1$family[[1]], gene = as.character(df1$gene[[1]]), dataset = df1$dataset[[1]]))
  }));#,addName="family_gene_data");
  res_df$gene = factor(res_df$gene, levels = levels(df5_$gene));
  #res_df$y = factor(res_df$y, levels = levels(df5$y))
  res_df
}

#' Infer the statistical families of the phenotypes
#' @param plot_data_all is the output of dh$plotData
#' @param facet how to facet the pltos
#' @param flip whehter to flip the plots
#' @param violin violin plots
#' @returns ggplots 
#' @export
plotData<-function(plot_data_all, facet="gene~pheno_data",flip  = TRUE,violin=TRUE){
  families = names(plot_data_all[[1]]); names(families) = families
   
  plot_all = lapply(families, function(family){
    df5 = .merge1_new(lapply(plot_data_all, function(pd)pd[[family]])) |> unite('pheno_data', pheno, dataset,sep="\n", remove=FALSE)
    
    fam = strsplit(family,"\\.")[[1]][[1]];
  #df5=subset(plot_data, family==fam)
  if(flip) facet ="pheno_data~gene";
  names(df5) =sub("name","gene",names(df5))
  
  df5$gene = gsub("_"," ",df5$gene)
  df5$gene = gsub(" ","\n",df5$gene)
  
  df5$gene = factor(df5$gene, levels = df5$gene[!duplicated(df5$gene)])
  
  df6=df5 ##subset(df5, family=="gaussian" | family=="ordinal")
  df7=(subset(df5, family!="gaussian"))
  pv6 = getPvals(df6)
  pv7 = if(fam=="binomial") getPvals(df7) else pv6;
  # color= if(length(unique(df4$dataset))>1) "dataset" else #"pheno"
 # facet= if(!is.null(df4[['transform']]) ) "transform~pheno" else "pheno"

  lens = c(length(table(df5$gene)), length(table(df5$pheno_data)))
  wrap=TRUE;
  title=""
  if(lens[1]>1 & lens[2]>1){
 
    wrap = FALSE
  }else if(lens[2]>1){
    title= df5$gene[1]
    facet="pheno_data"
  }else{
    title = df5$dataset[[1]]
    facet="gene"
  }
  ggp = NULL; ggp1 = NULL;ggp2=NULL; ggp1_flipped=NULL;
  if(nrow(df7)>0){
    df7$y = factor(df7$y, ordered=TRUE)
    
    ggp<-ggplot(df7, aes(x=y, y=value, color=pheno));#+facet_wrap(facet, scales="free");#+ggtitle(unlist(phens1))
    if(violin){
      ggp<-ggp+ggplot2::geom_violin()+geom_point()
    }else{
      ggp<-ggp+ggplot2::geom_boxplot()
    }
    if(!is.null(pv7)){
      pv7$y = factor(pv7$y, levels = levels(df7$y))
      
    ggp<-ggp+ggplot2::geom_text(data=pv7,
                                 mapping = aes(x=y, y=value,  label=pv), color="black")
    }
  }
  
  if(nrow(df6)>0){
    separator="______________"
    prbs=c(0.33,0.5,0.66)
    df6_1 =df6 |> unite("comb",gene,family,pheno_data,sep=separator)
    comb1=unique(df6_1$comb); names(comb1)=comb1
    
    quants_flipped=.merge1_new(lapply(comb1,function(c1){
      df6_2 = subset(df6_1, comb==c1)
      df6_2$y = as.numeric(as.character(df6_2$y))
      df6_2 = df6_2[order(df6_2$value),]
      v = unique(df6_2$value)
      names(v)=v
      .merge1_new(lapply(v, function(yv1){
        df6_3 = subset(df6_2, value<=yv1)
        q1=quantile(df6_3$y,na.rm=TRUE,probs = prbs)
        df_=data.frame(t(data.frame(q1)))
        df_
      }),addName="value")
    }), addName="comb")
    
    quants=.merge1_new(lapply(comb1,function(c1){
      df6_2 = subset(df6_1, comb==c1)
      df6_2$y = as.numeric(as.character(df6_2$y))
      df6_2 = df6_2[order(df6_2$y),]
      yv = unique(df6_2$y)
      names(yv)=yv
      .merge1_new(lapply(yv, function(yv1){
        df6_3 = subset(df6_2, y<=yv1)
        q1=quantile(df6_3$value,na.rm=TRUE,probs = prbs)
        df_=data.frame(t(data.frame(q1)))
        df_
      }),addName="y")
    }), addName="comb")
    quants1 = quants |> separate("comb", sep=separator, into=c("gene","family","pheno_data"))
    quants_flipped1 = quants_flipped |>  separate("comb", sep=separator, into=c("gene","family","pheno_data"))
    names(quants1) = gsub("\\.","",names(quants1)); 
    names(quants_flipped1) = gsub("\\.","",names(quants_flipped1)); 
    
    quants1$y = as.numeric(quants1$y)
    quants_flipped1$value = as.numeric(quants_flipped1$value)

    quants1$gene=factor(quants1$gene, levels = levels(df6$gene))
    quants_flipped1$gene=factor(quants_flipped1$gene, levels = levels(df6$gene))
    
    ggp1<-ggplot(quants1, aes(x=y, y=X50, ymin=X33, ymax = X66,color=pheno_data, fill=gene))
    ggp1<-ggp1+geom_line()+geom_ribbon(alpha=0.1)
    ggp1<-ggp1+ggplot2::geom_text(data=pv6,
                                mapping = aes(x=y, y=value, ymin=value, ymax=value, label=pv), color="black")
   # ggp1<-ggp1+ggplot2::geom_text(mapping = aes(x=y, y=value, label=pv), color="black",data = pv6)
    
    ggp1<-ggp1+labs(y="median gene expression for y<=yval", x="yval")
    
    
    ggp1_flipped<-ggplot(quants_flipped1, aes(x=value, y=X50, ymin=X33, ymax = X66,color=pheno_data, fill=gene))
    ggp1_flipped<-ggp1_flipped+geom_line()+geom_ribbon(alpha=0.1)
    ggp1_flipped<-ggp1_flipped+ggplot2::geom_text(data=pv6,
                                  mapping = aes(x=value, y=y, ymin=value, ymax=value, label=pv), color="black")
    # ggp1<-ggp1+ggplot2::geom_text(mapping = aes(x=y, y=value, label=pv), color="black",data = pv6)
    
    ggp1_flipped<-ggp1_flipped+labs(y="median pheno for expression<=val", x="val")
    
    
    ggp2<-ggplot(df6, aes(x=y, y = value, color=pheno, fill=pheno, shape = dataset))+geom_point()
    ggp2<-ggp2+ggplot2::geom_text(data=pv6,
                                  mapping = aes(x=y, y=value, label=pv), color="black")
    
  }
  if(wrap){
    ggp<-ggp+facet_wrap(facet,scales = "free")+ggtitle(title)
    ggp1<-ggp1+facet_wrap(facet,scales = "free")+ggtitle(title)
    ggp1_flipped<-ggp1_flipped+facet_wrap(facet,scales = "free")+ggtitle(title)
    
    ggp2<-ggp2+facet_wrap(facet,scales = "free")+ggtitle(title)
    
  }else{
    ggp<-ggp+facet_grid(facet,scales = "free")+ggtitle(title)
    ggp1<-ggp1+facet_grid(facet,scales = "free")+ggtitle(title);#+scale_y_continuous(transform="log")
    ggp1_flipped<-ggp1_flipped+facet_grid(facet,scales = "free")+ggtitle(title);#+scale_y_continuous(transform="log")
    
      ggp2<-ggp2+facet_grid(facet,scales = "free")+ggtitle(title);
  }
 
 resu =  list("binomial"=ggp,"gaussian"=ggp1, "gaussian1"=ggp2, "flipped"=ggp1_flipped)
 if(flip) resu = lapply(resu, function(r1)r1+ggplot2::coord_flip())
 resu
  })
}

filter_comb<-function(comb2_new, ang1){
  #comb2_filtered = lapply(comb2_news, function(comb2_new){
    #  nme_new = names(comb2_new); names(nme_new)=sub("empty","",nme_new);# nme_new=sub("empty","",nme_new)
    lapply_filter(comb2_new, function(nme1){
      lapply_filter(nme1, function(nme2){
        lapply_filter(nme2, function(nme3){
          lapply_filter(nme3, function(nme4){
            varnames = nme4$varnames
            if(paste(varnames,collapse=";") %in% nme_ang1) nme4 else NULL
            #                  paste(nme1,nme2,nme3,nme4,sep=".")
          })
        })
      })
    })
    
  #})
  #comb2_filtered
}

mergeAll = function(comb2_new, beam){
  comb1 = .merge1_new(lapply(comb2_new, function(c){
    .merge1_new(lapply(c$angles, function(c1){
      
      .merge1_new(c1,addName="pow")
    }),addName="func")
  }), addName="prev") 
  if(is.null(comb1)) return(NULL)
   #comb1$prev 
   o =  order(comb1$value)
   beam1 = min(beam, length(o))
   comb1[o[1:beam1],]
  
}
permuteLabel<-function(y,certainty,na_inds,
                       levs = levels(y[,1]),
                       offset = 2:length(levs)-1
                       ){
  y_orig = y[na_inds,,drop=FALSE]
  names(certainty) = rownames(y)
  alt_inds=lapply(offset, function(i){
    nrow(y)+(i-1) * length(na_inds) +  1:length(na_inds)
  })
  
  
  weights_new = rep(1, nrow(y))
  names(weights_new) = rownames(y)
  y_new = as.character(y[,1])
  y_new[na_inds] = levs[1]
  names(y_new)[1:nrow(y)] = rownames(y)
  
  for(i in 1:length(alt_inds)){
    ai = alt_inds[[i]]
    weights_new[ai] = rep(1, length(ai)) #(1-certainty[na_inds])/length(alt_inds)
    names(weights_new)[ai] = paste(rownames(y)[na_inds],"alt",i,sep=".")
   
    y_new[ai] = levs[i+1]
    names(y_new)[ai] = names(weights_new)[ai]
  }
  mi1 = match(y_orig[,1], levs)
  original_inds = rep(0, length(mi1));
  cert1 = certainty[na_inds]
  mat1 = cbind(mi1, cert1)
  mat2 = t(apply(mat1, 1,function(v){
    v1 = rep(0, length(levs))
    v1[v[1]] = v[2]
    v1[-v[1]] = (1-v[2])/(length(levs)-1)
    v1
  }))
  weights_new[na_inds] = mat2[,1]
  for(i in 1:length(alt_inds)){
    weights_new[alt_inds[[i]]] = mat2[,i+1] 
  }
  for(i in 1:length(mi1)){
    x = mi1[i];
    if(x==1){
      original_inds[i] =  (na_inds[i]) 
    }else{
      original_inds[i] =  alt_inds[[x-1]][i]
    }
  }
  
 #weights_new[original_inds]
 
  y_new2 = data.frame(list(y=factor(y_new, levels = levs)))
 
  list(y = y_new2,
#       y_orig = y_orig,
       original_inds = original_inds,
       weights = weights_new, offset = offset, alt_inds = alt_inds)
}

## expands to replace proportion with NA
expandData<-function(data, y, certainty,family,weights,  mult = 100 
){
  na_inds = which(certainty<1)
  non_na_inds = 1:nrow(y)
  non_na_inds = non_na_inds[-na_inds]
  if(length(na_inds)==0){
    return(list(dataset = data, y= y,  weights =weights, na_inds = na_inds, non_na_inds = non_na_inds, 
                original_inds = c(),
                alt_inds = c()))
  }
  .check_data(data, y)  ## checks rownames match
  if(max(certainty)>1.0) stop("!!")
  if(min(certainty<0.0)) stop("!!")
     y_alts = permuteLabel(y, certainty, na_inds)  
    y_new = y_alts$y
    weights = y_alts$weights * mult
  offset = y_alts$offset
  d_new =  lapply(data, function(d){
    d_out = d;
    for(i1 in offset){
      d1 = d[na_inds,,drop=FALSE];
      rownames(d1) = paste(rownames(d)[na_inds],"alt", i1, sep=".")
      d_out = rbind(d_out,d1)
    }
    d_out
  })
  if(family[[1]]=="binomial"){
    y_new[,1] = as.numeric(y_new[,1])
  }
  list(y = y_new, dataset=d_new, na_inds=na_inds,non_na_inds = non_na_inds, 
     
       original_inds = y_alts$original_inds,
      alt_inds = y_alts$alt_inds,
       weights =weights)
  
}


.check_data<-function(data, y){
  non_na = apply(y,2,function(x) length(x[!is.na(x)]))
  if(min(non_na)==0) warning("one y column has all NA")
  rn_y = rownames(y);
  if(length(rn_y)==0) warning(" define rownames for y");
  rns = lapply(data, function(d){
    rnd = rownames(d);
    if(length(rnd)==0) warning(" define rownames for each data object");
    mi1 = match(rnd, rn_y)  ;mi2 = match(rn_y,rnd)  ;
    if(length(which(is.na(mi1)))>0) warning(" cannot match rownames from data  to y")
    if(length(which(is.na(mi2)))>0) warning(" cannot match rownames from data to y")
    if(mi1[!is.na(mi1)][1]!=1) warning("not a match")
  });
  
}

plot_angle_vs_pv<-function(comb2_new, alpha =.5, k1 = 1){
  ri = comb2_new[[1]]$pvs
  comb_ = comb2_new[[1]]$angles
  all_angles = attr(comb_,"all")
  typs = names(ri); names(typs) = typs
#  typ1 = typs[[1]]; ni1 =names(ri[[typ1]])[[1]] 
plots_all = .merge1_new(lapply(typs, function(typ1){
    ni = names(ri[[typ1]]); 
    names(ni )=ni
   plots_all1 =  .merge1_new(lapply(ni, function(ni1){
        ang_all = all_angles[[typ1]][[ni1]]
        rn = rownames(ang_all); names(rn) = rn
        cn = colnames(ang_all); names(cn) = cn
        mi2 = match(names(ri[[typ1]][[ni1]]), cn)
        cn_ind = 1:length(cn); names(cn_ind) =cn
        pval_all =.merge1_new(lapply(cn_ind, function(x) {
        # pval = unlist(ri[[typ1]][[ni1]][[cn[x]]]$pvs_sep[[1]])
         pval = unlist(ri[[typ1]][[ni1]][[cn[x]]]$pvs[[1]])
         
         mi3 = match(rn,names(pval))
         angle = ang_all[mi3,x]
         Column = names(pval)
         cbind(Column,data.frame(cbind(pval, angle)))
        }), addName="gene")
        
      comb11  = pval_all  
       
     plots = .merge1_new(lapply(rn, function(rn1){
        df = subset(comb11, Column==rn1)
        
          plot_outliers(df, "angle","pval",title=paste(rn1, typ1, ni1))
         
     }
     ), addName="rn")
     plots
    }), addName="ni")
  plots_all1
  }))
 plots_all
  

}

.extrAngles<-function(angleH,comb_all2, incl){
  angles1=angleH$angles;cols_incl1=angleH$cols_incl 
  nme_trans = names(angles1[[1]][[1]]); names(nme_trans) = nme_trans
  names(incl) = incl
  ang_extracted=lapply(nme_trans, function(nme_t1){
    nme_pow = names(angles1[[1]][[1]][[nme_t1]]); names(nme_pow)=nme_pow
    lapply(nme_pow, function(nme_p1){
      ea1 = lapply(incl, function(inc1){
      ang1 = angles1[[inc1]]
      if(is.null(ang1)) return(NULL)
      col_incl = cols_incl1[[inc1]]
      ang2=ang1[[1]][[nme_t1]][[nme_p1]]
      mi2 = match(comb_all2[[nme_t1]][[nme_p1]]$names,colnames(ang2))
      ang2[,mi2,drop=FALSE]
      })
      ea_all = ea1[[1]]
      if(length(ea1)>1){
        for(kk2 in 2:length(ea1)){
          ea_all = ea1[[kk2]]+ea_all
        }
      }
      ea_all
    })
  })
  ang_extracted
}



## this is a class which holds a data object and interacts with the coordination node
.getAllSparseMatrices<-function(data, hasNA=TRUE, convertToBigMatrix=FALSE, min_variance =0.001, max_na_proportion=0.99){
  rn = unlist(lapply(data, function(d1) rownames(d1)))
  rn = rn[!duplicated(rn)]
  lapply(data, function(mat){
   m1 =  .getSparseMatrices(mat, hasNA=hasNA, convertToBigMatrix = convertToBigMatrix,rn = rn)
   
     sv = sparse_variance(m1$matrix)
     na_cnt = colSums(m1$matrixNA)/nrow(m1$matrixNA)
     m2 = lapply(m1, function(m11) m11[,!is.na(sv) & sv>=min_variance & na_cnt<=max_na_proportion, drop=FALSE])
  m2
  })
  
}
##this function removes NAs
## if no NA matrixNA is just empty matrix
.getSparseMatrices<-function(mat, hasNA=TRUE, convertToBigMatrix=FALSE,rn = rownames(mat)){
  mi1 =  match(rownames(mat), rn)
  mi0 =  match(rn,rownames(mat))
  newNA=TRUE
  if(length(mi1)==length(rn)){
    if(max(abs(apply(cbind(mi1, 1:length(rn)),1,diff)))==0) newNA=FALSE
  }
  newNA = length(which(is.na(mi0)))>0
  
  if(!hasNA& !newNA){
    if(convertToBigMatrix){
      stop(' not supported in this version')
#      m2=matrix(0, nrow = nrow(mat), ncol = ncol(mat))
#      res1 = list(matrix = as.big.matrix(mat),  matrixNA = as.big.matrix(m2)
                
      #)
    }else{
      mat1 = if(typeof(mat)=="S4") mat else Matrix(mat);
      res1 = list(matrix = mat1,
                  matrixNA = Matrix(0,nrow(mat) , ncol(mat), sparse = TRUE)
      )
    }
  }else{
    if(newNA){
      m1=apply(mat,2,function(v){
        v1 = v[mi0]
        mv = mean(v, na.rm=TRUE)
        if(is.na(mv)) mv =0
        v1[is.na(v1)]=mv
        v1
      })
      rownames(m1) = rn
      m2 = apply(mat,2,function(v){
        v1 = rep(1, length(rn))
        v1[mi1[!is.na(v)]]=0
        v1
      })
      rownames(m2) = rn
      
    }else{
      m1=apply(mat,2,function(v){
        mv = mean(v, na.rm=TRUE)
        if(is.na(mv)) mv =0
        v[is.na(v)]=mv
        v
      })
      m2 = apply(mat,2,function(v){
        v1 = rep(0, length(v))
        v1[is.na(v)]=1
        v1
      })
    }
    if(convertToBigMatrix){
      stop("not supported")
#      res1 = list(matrix= as.big.matrix(m1), matrixNA = as.big.matrix(m2))
    }else{
      res1 = list( matrix = Matrix(m1, sparse=TRUE),matrixNA = Matrix(m2, sparse=TRUE)) 
    }
  }
  res1
}

getFullModels<-function(all_models){
  .nonZero(lapply(all_models, function(all_model1){
    .nonZero(lapply(all_model1, function(all_model2){
      .nonZero(lapply(all_model2, function(all_model3){
        all_model3[names(all_model3) %in% "full"]
      }))
    }))
  }))
}



#' Infer the statistical families of the phenotypes
#' @param y_mat a matrix of phenotypes, with columns as variables and rows as samples
#' @param max_ordinal  maximum number of values before we consider an ordinal value as a continuous value
#' @returns a list with the statistical families detected
#' @export
getFamily<-function(y_mat, max_ordinal=getOption("max_ordinal",10)){
  types = attr(y_mat, "types")
  
  if(!is.null(types)){
    indst = 1:length(types)
    names(indst) = names(y_mat)
    family = (lapply(indst, function(i){
      typ = types[[i]]
      if(typ=="double") return("gaussian")
      if(typ=="boolean") return("binomial")
      if(typ=="integer") {
        tbl=if(is.list(y_mat)) table(y_mat[[i]]) else table(y_mat[,i])
        if(length(tbl)<=2) return("binomial")
        if(length(tbl)>max_ordinal) return("gaussian")
        return("ordinal")
      }
      if(typ=="character"){
        tbl=if(is.list(y_mat)) table(y_mat[[i]]) else table(y_mat[,i])
        if(length(tbl)<=2) return("binomial")
        return("multinomial")
      }
    }))
    subinds = unlist(lapply(family, length))==0
    return(family)
  }
  if(typeof(y_mat)=="list"){
    nmey = names(y_mat); names(nmey)=nmey
    family = lapply(nmey,function(ynme){
      y  = y_mat[[ynme]]
      if(!is.numeric(y)){
        y = as.factor(y);
      }
      if(is.factor(y)){
        return(if(length(levels(y))<=2 )"binomial" else "multinomial")
      }
      if(length(unique(y[!is.na(y)]))<=2) return("binomial")
      vals = unique(y)
      if(sum(abs(vals-round(vals)), na.rm=TRUE)<1e-9) {
        if(length(table(vals))>max_ordinal) return("gaussian")
        return("ordinal")
      }
      return("gaussian")
    })
    return(family)
  }else{
    
    famsy = (apply(y_mat,2,function(y){
      if(!is.numeric(y)){
        y = as.factor(y);
      }
      if(is.factor(y)){
        return(if(length(levels(y))<=2 )"binomial" else "multinomial")
      }
      if(length(unique(y[!is.na(y)]))<=2) return("binomial")
      vals = unique(y)
      if(sum(abs(vals-round(vals)), na.rm=TRUE)<1e-9){
        if(length(vals)>max_ordinal) return("gaussian")
        return("ordinal")
      }
      return("gaussian")
    }))
    famsy
  }
}




#' Data holder class
#'
#' @description
#' A class that encapsulates a dataset holder
#'
#' @details
#' Available methods:
#' \itemize{
#'   \item \code{new()} - Create a new instance
#'   \item \code{name()} - Get dataset name
#'   \item \code{clone()} - Clone the object
#' }
#'
#' @export
dataH<-R6::R6Class("dataH", 
                   inherit = analysisBase,
           
 private = list(
   data ="environment",
   models="list", ## this stores the saved models made as fitting progresses
 
    type="character",  
  plot_results="list",

 
  angle_plots="list",
  levs="list",
   data_id="character",
    dbDir="character",
  na_inds = "list",  ## these are for imputing uncertain values
  alt_inds = "list",
  mult="numeric",
  na_probs_ordered="list",
  original_inds ="list",  ## what is the indices in new matrix of the na_inds original values
  original_rows = "list", ## what is indices of original rows
  #returns the weights of the uncertain samples ordered
  sample_na_weights=function(){
    mult = private$mult
    if(length(private$na_inds)==0) return(c())
    w = private$data$weights[private$na_inds]
    for(alt in private$alt_inds){
      w = cbind(w,private$data$weights[alt])
    }
    sort(apply(w, 1, function(v) max(v)) )/mult
  },
  #auc for na samples
  sample_auc=function(pr){
    na_inds = private$na_inds
    y = self$y()[[1]]
    orig_inds = private$original_inds
  
    #y = y_orig ## already na_inds
    #df1 =cbind( pr[[1]][na_inds,,drop=FALSE],y[[1]][na_inds,,drop=FALSE])
    rocs =lapply(1:ncol(y),function(jk){
        roc1 = roc(  y[orig_inds,jk],
                     pr[[1]][na_inds,jk])
        roc1$auc
    })
    rocs
  },
  
 
  combineAngles1=function(angleH, incl, sumAngle, prev_signature, topn = 1e6, nvar=0){ 
    #$types
    flags = private$flags;
    angles_only = .readFlag(flags,'angles_only', TRUE)
    #if(angles_only) topn = 1000;
   # topn_default = if(angles_only)1000 else 20
  
  #  topn =.readFlag(flags,'topn', topn_default)
   
    onlyAll = .readFlag(flags,'only_all',FALSE)
    angles1=angleH$angles;cols_incl1=angleH$cols_incl 
    nme_trans = names(angles1[[1]][[1]]); names(nme_trans) = nme_trans
    types = incl$types; names(types) = types
    excl = incl$excl
    # nmes_angs1 = names(angles1); names(nmes_angs1)=nmes_angs1
    #nme_t1 = nme_trans[[1]]; nme_p1 = names(angles1[[1]][[1]][[nme_t1]])[[1]]; inc1 = types[[1]]; jk=1
    comb_all2=lapply(nme_trans, function(nme_t1){
      nme_pow = names(angles1[[1]][[1]][[nme_t1]]); names(nme_pow)=nme_pow
      lapply(nme_pow, function(nme_p1){
        comb_all=lapply(types, function(inc1){
          ang1 = angles1[[inc1]]
          if(is.null(ang1)) return(NULL)
         # ang2=ang1[[1]][[nme_t1]][[nme_p1]]
          ab = lapply(ang1, function(a2){
            Matrix::colSums(a2[[nme_t1]][[nme_p1]], na.rm=T)
          })
          if(length(ab)==1){
            cs = ab[[1]]
          }else{
            cs = apply(data.frame(ab),1,sum, na.rm=T)
          }
          col_incl = cols_incl1[[inc1]]
          
          #   excl1 = excl[unlist(lapply(excl, function(ex) ex[3]==nme_t1 && ex[1] == inc1 && ex[4] ==nme_p1))]
          if(length(excl)>0){
            mi2 = match(excl, names(col_incl))
            col_incl[mi2[!is.na(mi2)]]=FALSE
          }
          cs[col_incl]
        })
        top_angles=whichpart1(comb_all, n=topn, return_scores=TRUE)
        t1 = .merge1_new(lapply(top_angles, function(ta){
          data.frame(list(names = names(ta), value=ta))
        }),addName="data")
        if(is.null(t1)) return(t1)
        
        t1 = t1[order(t1$value),]
        signature=if(prev_signature=="") t1$names else paste(prev_signature, t1$names, sep=";")
        t2 =   t1 |> tibble::add_column(sumAngle, signature,nvar= nvar+1);
        #t2=subset(t2, value<999)
        
        ##add norm
        
        levs = unique(t1$data) ; names(levs) = levs
        t4 =  .merge1_new(lapply(levs, function(l){
          t3 = subset(t2,data==l )
          indsk= match( t3$names,names( private$data$norm[[l]]))
          t3 |> tibble::add_column(norm=private$data$norm[[l]][indsk])
        }))
        t4[order(t4$value),,drop=F]
        ##
      })
    })
    comb_all2
  },
  
   makeModels=function(vars2, inds1){
     stop("not used?")
     phens = private$phens; flags = private$flags
     checkRMSV = .readFlag(flags,"checkRMSV",FALSE)
     d = private$data
     logpthresh= log(.readFlag(flags,"pthresh",1e-3))
     project=.readFlag(flags,"project",TRUE)
     useoffset=.readFlag(flags,"useoffset",TRUE)
  verbose=.readFlag(flags,"verbose",FALSE)
     if(!is.null(flags[['useglm']])) stop("define useglmnet not useglm")
     useglm=.readFlag(flags,"useglmnet",FALSE)
     inds1 = inds#[[nmes_inds1]]
     phens1 = phens#[[nmes_inds1]]
     #k=inds1[[1]]; d = datas[[1]]
     mods1 = lapply(inds1, function(k){
       # print(k)
      # if(verbose)print(k)
       # lapply(datas[names(datas) %in% train_nme], function(d){
       mods = d$makeModels(models,phens, vars2,k,beam,  flags=flags)
       
     
       mods
       #})
       #})
     })
     if(length(mods1)==0) stop("!!")
     models=mods1
     #})
     vars = names(models[[1]])
     names(vars) = vars
     models2 = lapply(vars, function(v){
       # lapply(models, function(models1){
       m3 = lapply(models, function(m){
         m[[v]]
         #m2[unlist(lapply(m2, length))>0]
       })
       m3[unlist(lapply(m3, length))>0]
       #})
     })
     #  print(names(models2))
     models2
   },
  
   select_k=function(analysis, k1,
                     means_y_k = private$data$means_y(k1), force=FALSE,
                     minvars = .readFlag(private$flags,"min",0),
                     maxvars = .readFlag(private$flags,"max",1e6)
                   ){
     self$updateTrain(k1, means_y_k=means_y_k, force=force);
     verbose=getOption("verbose",FALSE)
     if(is.null(private$phens)){
       stop("run  dh$update(phens, flags, transform_x) before running select")
     }
     expt_id = super$expt_id();
     show_pvalue_plots=.readFlag(flags, "show_pvalue_plots",FALSE) 
     stop_y = random_identifier
    topn = .readFlag(flags, 'topn',20)
     
     
     useAngles = .readFlag(flags,"angles_only", TRUE)
     
     logpvthresh = log(.readFlag(flags,"pthresh",0.1))
     beam= .readFlag(flags,"beam",1)
     comb20 = NULL;
     private$plot_results[[k1]] = list()
     # vars_l = analysis$nextVars(expt_id, flags)
     nvar=0;
     vars_l_todo = analysis$getTodo(private$flags, private$phens)
     vars_all = list();
     while(length(vars_l_todo$todo1)>0 ){
      # direct = direction[[min(nvar+1, length(direction))]]
       comb2_new1 = try(self$multiAnglesAndPv(comb20 , k1,expt_id, vars_l_todo))
       if(inherits(comb2_new1,"try-error")) break;
      #  comb21 =  lapply(comb2_new1, function(x) x$pvs)
        if(nrow(comb2_new1)==0){
          vars_l_todo$todo1 = vars_l_todo$todo1[-1]
          if(length(vars_l_todo$todo1)==0) vars_l_todo$stop=TRUE;
          next;
        }
##         private$savePvals(flags,phens,k1, dh$name(), vars_l_todo$vars_l,comb21)# no need to save here, just keep
         private$savePvals(k1, dh$name(), vars_l_todo$vars_l,comb21)# no need to save here, just keep
         #try(self$multiAnglesAndPv(comb2, phens, k1,flags,expt_id, vars_l_todo))
      
       data_nme=self$name();
#       comb2_news1 = list(comb21); names(comb2_news1) = self$name()
       comb2_news = list(all=comb2_new1)
       ang1=analysis$savePvalsAndNextVars(vars_l_todo,comb2_news,data_nme,  k1)
       
       if(!useAngles){
         rand_ind=grep(random_identifier, ang1$model)
         non_rand_ind = grep(random_identifier, ang1$model, inv=TRUE)
         if(nvar < minvars && min(rand_ind)==1){
           rand_ind = rand_ind[rand_ind>min(non_rand_ind)]
         }
         minv = min(length(ang1), topn, rand_ind)
         
       #  minv = min(length(ang1), topn, grep(random_identifier, names(ang1)))
         ang1 = ang1[1:minv,,drop=FALSE];
         #nme_ang1 = names(ang1)
         comb_filtered = 
           comb2_new1[match(ang1$model,comb2_new1$model),,drop=F]
         comb_new1=self$calcPvs(comb_filtered, k1, expt_id)
         comb2_news = list(all=comb2_new1)
         
        }
       # grep(random_identifier, names(ang2))
       
       vars_l_todo_new= analysis$nextVars( vars_l_todo,  k1,logpvthresh,beam, 
                                          comb2_news,  ## if we use DB?
                                      
                                          stop_y = if(nvar<minvars) NULL else stop_y, 
                                          verbose=verbose)
       
       #vars_l_todo_new
      
       if(vars_l_todo_new$moveNext){
       
         comb20 = comb2_new1
       }
       vars_l_todo = vars_l_todo_new
       nvar = vars_l_todo$vars_l$nvar[[1]]
       if(is.na(nvar)) break;
       
       if(verbose) print(names(vars_l_todo$vars_l))
       vars_all[[nvar]] = vars_l_todo$vars_l
       if(nvar>=maxvars) break;
      
      
     }
     if(length(vars_all)>0) names(vars_all) = paste("nvar",1:length(vars_all),sep="_")
    
     #if(keepAll)
       return( vars_all)    
     #vars_l_todo$vars_l
   },
   var_thresh = function(qq_t){
     lapply(private$data$vars, function(v) quantile(v, qq_t))
   },
 
   initTrain=function(  verbose=FALSE, force=FALSE){
  
         private$data$initTrain( private$phens,private$flags,private$transform_x, verbose=verbose, force=force)
   },
   updateLOOC=function( varn=c(),folds = NULL, verbose=FALSE, force=FALSE){
     private$data$updateLOOC( private$phens,private$flags,varn=varn,folds = folds, force=force, verbose=verbose); ### update training object - updates all
   },


   findPrev=function(comb20, expt_id, var_names, k){
     prev_i1 = private$models[[k]]$get1(var_names);
     if(length(var_names)==0){
        b_i_name=c()
       Wall =NULL;
       project=.readFlag(private$flags,"project",TRUE)
       useoffset=.readFlag(private$flags,"useoffset",TRUE); beam=1;
       empty  = private$data$makeNextModel(private$models[[k]],NULL,b_i_name,private$phens,k,beam, ypred=NULL, Wall = Wall,
                                 project=project, logpthresh =0)
     #  empty1=initialStateObj(private$phens)
       return(empty)
     }
     if(is.null(private$sigs)){
       nmes= unlist(lapply(var_names, function(x) paste(x,collapse=".")))
       if(length(nmes)==0)nmes="empty"
       nmes0 = nmes[[length(nmes)]]
       nme1 = strsplit(nmes[length(nmes)],"\\.")[[1]]
       if(length(nme1)>4){
         nme1[4] = paste(nme1[4:length(nme1)], collapse=".")
       }
       str = paste(nmes[-length(nmes)], collapse=";")
       if(str=="") str="empty"
       comb20_1 = comb20[[str]][[nme1[3]]]
       #lapply(comb20_1,)
       #names(comb20_1)=NULL
       ab = unlist(comb20_1,recursive=FALSE)
      li3 = lapply(ab, function(ab1){
        if(nmes0==names(ab1$var_names)[[length(ab1$var_names)]]) ab1 else NULL
      })
      li3=li3[unlist(lapply(li3, length))>0]
      if(length(li3)>1) stop("problem")
     
      prev_i2 = if(length(li3)==0) NULL else li3[[1]]
      # if(length(which(duplicated(names(ab))))>1) stop("wrong")
      ## prev_i2= comb20_1[[nme1[4]]][[nme1[2]]]
      
      # prev_i2= ab[[nme1[[2]]]]
       if(!is.null(prev_i2) && prev_i2$var_names[[length(prev_i2$var_names)]][[4]]!=nme1[[4]]){
         stop("problem")
       }
       
     }else{
       
       prev_i2 =   private$sigs$loadPrev(expt_id, prev_i, k, data_nme = private$nme)
     }
    
     return(prev_i2);
   },
   res_inner=function(comb_,prev_i2, k, expt_id){  ##changes format
     phens = private$phens;
     flags = private$flags;
     nme_comb = names(comb_); names(nme_comb) = nme_comb
     #nme_c1 = nme_comb[[1]]; nme_p1 = names(comb_[[nme_c1]])[[1]]; ik=1
     #print("HHHHHHH")
     res_inner1=lapply(nme_comb, function(nme_c1){
       nmesp1 = names(comb_[[nme_c1]]); names(nmesp1) = nmesp1
       lapply(nmesp1, function(nme_p1){
         #print(nme_p1)
         comb = comb_[[nme_c1]][[nme_p1]]
         if(length(comb)==0 || nrow(comb)==0) return(NULL)
         num_pvals1 = nrow(comb)
         inds1p = 1:num_pvals1; names(inds1p) = comb$names[1:length(inds1p)]
         nxt_vars = lapply(inds1p, function(ik){
          #print(ik)
           b_i_name = c(comb$data_type[[ik]], comb$names[[ik]], nme_c1,nme_p1)
           angle=comb$value[[ik]]
          # if(angles_only || b_i_name[3]==random_identifier){ ## no point calculating pvalue for random, use angles
             b_i = private$data$convert(b_i_name)
             nv = list(angle = angle, var = c(prev_i2$var, list(b_i)), 
                       angles = c(prev_i2$angles, angle),
                       cum_pv=0, cumpv_all=0,
                       var_names = c(prev_i2$var_names, list(b_i_name)),
                       varnames = c(prev_i2$varnames, paste(b_i_name, collapse="."))
             )
            
             #  print(nv)
             nv$sumAngle = sum(nv$angles);
             
           #}
           names(nv$var_names) = nv$varnames;
           if(inherits(nv,"try-error")) {
             warning(paste(nme_c1, "error"))
             return(NULL)
           }
           nv
         })
         
        
         nxt_vars
             
       })
     })
     res_inner1
   },
res_inner2=function(comb_,prev_i2, k1, expt_id){
  phens = private$phens;
  flags = private$flags;
  varinds= 1:nrow(comb_);
  nme_inds = match(c("data","names","transform", "param"), names(comb_))
  pvs = lapply(varinds, function(i){
  #  print(i)
    b_i_name = unlist(comb_[i,nme_inds])
    nv= private$getPvsAll( prev_i2, b_i_name,k1,  prev_i2$Wall, angle=comb_$value[i]  )
    nv
  })
  names(pvs) = comb_$model
  new_col = .merge1_new(lapply(pvs, function(pv){
    pvals = unlist(pv$calcPvalue())
    df = data.frame(list(logLiks = sum(-1*unlist(pv$logLiks)), 
                                                  pvals = .sumChisq(pvals)))
    df
  }))
 
 
  if(FALSE){
    cf = .merge1_new(lapply(pvs, function(pv){
      pvals = unlist(pv$calcPvalue())
      df = data.frame(list(logLiks = -1*unlist(pv$logLiks), 
                          
                           angles = unlist(pv$angle), 
                           pvals = pvals, logLiks0 = unlist(pv$logLiks0)))
      df
    }), addName = "model")
    cor(cf[,1:3], use="pairwise.complete.obs")
  }
  comb_$value=new_col$pvals;
  #cbind(comb_, new_col)
comb_
},
   
   simplify = function(ri){
     ri_out=lapply(ri, function(ri1){
       lapply(ri1, function(ri2){
         lapply(ri2, function(ri3){
           ri3$simplify()
           
           #list(pvs = ri3$pvs, pvs_all = ri3$pvs_all, var_names = ri3$var_names)
           return(ri3)
         })
       })
     })
     ri_out
   },
##equivalent of combinedAngles1 but for predefined subsignature
predefined=function(incl1,prev_signature, sumAngle){
  dt1 = lapply(private$data$data, function(d) which(incl1 %in% colnames(d)))
  dt1 = dt1[unlist(lapply(dt1, length))>0]
  lapply(private$transform_x, function(tx){
    lapply(tx$params, function(tx1){
      .merge1_new(lapply(dt1, function(ind){
        signature=        apply(cbind(prev_signature, incl1[ind]),1,paste,collapse=";")
        
        data.frame(list(names = incl1[ind],value = 0,sumAngle=sumAngle, signature=signature ,
                        norm=private$data$norm[[ind]][match(incl1[ind],names(private$data$norm[[ind]]))]))
      }),addName="data_type")
    })
  })
  
},
   combinedAngles=function( varnames, incl, k, g_incl, qq_t, sumAngle,  addPlot=FALSE, topn = 1e6){ #phens, varnames, incl=incl, k=k, type=type
      type=private$type
      phens = private$phens;
      flags = private$flags; 
     prev_signature =paste(unlist(lapply(varnames, function(vn)vn[2])),collapse=";")
     var_t = private$var_thresh(qq_t)
     if(length(which(names(private$data$data) %in% incl$types))==0) stop("incl does not match data")
     v2 = unlist(lapply(varnames, function(x) x[[2]]))
     incl2 = incl$incl[!(incl$incl %in% v2)] 
     if(length(incl2>0)){  ## use pre-defined
        comb_angle1 = private$predefined(incl2, prev_signature, sumAngle)
     }else{
     
         angles=  private$data$getAngles1(phens,varnames,incl,k=k, type=type)
         angles =angles[ unlist(lapply(angles, length))>0]
         angleH=list(angles=angles,
                     cols_incl = private$data$cols_incl(var_t,incl$types, g_incl,excl=varnames)) ### fix 
         comb_angle1 =  private$combineAngles1(angleH, incl,  sumAngle, prev_signature, topn = topn, nvar = length(varnames))
         if(addPlot){
           all_angles = .extrAngles(angleH,comb_angle1, incl$types)
            attr(comb_angle1,"all")=all_angles;
         }
     }
     comb_angle1
   },
   getPvsAll=function( prev_i2, b_i_name,k, #   prev_i = vars_l1[[nmed]]
                      Wall, # =lapply(subphens, function(f) matrix(nrow=0,ncol=0)),
                      angle=0){
     flags = private$flags; phens = private$phens;
     project=.readFlag(flags,"project",TRUE)
     useoffset=.readFlag(flags,"useoffset",TRUE)
     useglm = .readFlag(flags,'useglmnet',FALSE)
     d = private$data
     
     beam=0
     Wall = prev_i2$Wall
     prev_i1 = d$makeNextModel(private$models[[k]], prev_i2,b_i_name,phens,k,beam, ypred=NULL, Wall = Wall,
                               project=project, logpthresh =0)
     prev_i1$angle=  angle
     prev_i1$angles = c(prev_i2$angle, angle)
     prev_i1$sumAngle = sum(prev_i1$angles);
     prev_i1
     #   pvs_all = pvs_all[unlist(lapply(pvs_all, length))>0]
     # pvs_all
   }
 ),
 
 public = list(
   
  # all_models="list",
   
   #' @description Create a new instance
   #' @param data a list of matrices (of different modalities), with columns as variables and rows as samples
   #' @param y phenotype matrix, with columns as outcomes and rows as samples
   #' @param certainty the certainty of each observation, expressed as a probability of being correct. Default is to treat each observation as certain
      #' @param nme The name of the data objetct. 
   #' @param flags list of options, described in the vignette
   #' @param transform_x a transformation object from the function getTransformation
   #' @param family the statistical family of phenotype y, can be calculated by getFamily
   #' @param fix.names remove . character from sample names and replace with _
   #' @param dbDir dir for database to store results to speed up re-reruns.  Can be NULL
   #' @param folds folds to use for cross validation 
     initialize=function(
    data,
    y,
    nme,
    flags ,
    folds =  getFolds(nrow(y), nfold = flags$nfold, batch=flags$batchsize),
    certainty = rep(1, nrow(y)),
    family= getFamily(y),
    fix.names=FALSE,
         dbDir=NULL
   ){
    super$initialize(nme,dims =lapply(d$data, dim),  flags=flags, dbDir=dbDir);
       if(!fix.names && length(grep("\\.",colnames(y)))>0) stop("cannot have . in the colnames of y.  Can use fix.names=TRUE")
       colnames(y) = gsub("\\.","_",colnames(y))  ## no . allowed
      for(k in 1:length(data)){
        if(!fix.names && length(grep("\\.",colnames(data[[k]])))>0) stop("cannot have . in the colnames of y")
        colnames(data[[k]]) = gsub("\\.","_",colnames(data[[k]]))  ## no . allowed
        
      }
       weights = rep(1, nrow(y))
       private$plot_results=list();
    #   private$transform_x = transform_x;
    private$levs = lapply(y,function(yc) levels(yc) )       
    private$mult= .readFlag(flags,"mult",100)
    private$original_rows = 1:nrow(y)
   # private$angle_plots = list();
    d = expandData(data, y, certainty,family,  weights, mult = private$mult)
    private$na_inds = d$na_inds; private$alt_inds = d$alt_inds;
   private$original_inds = d$original_inds
    memDir=NULL
    useDB=!is.null(dbDir);
    convertToBigMatrix=FALSE #.readFlag(flags,"covertToBigMatrix", FALSE)
    hasNA=.readFlag(flags,"hasNA", TRUE)
    preprocessed=.readFlag(flags,"preprocessed", FALSE)
    max_na_proportion =.readFlag(flags,"max_na_proportion",0.99)
    min_variance =.readFlag(flags,"min_variance",-1)
    
    mat = .getAllSparseMatrices(d$dataset,hasNA=hasNA, convertToBigMatrix=convertToBigMatrix,min_variance = min_variance, max_na_proportion=max_na_proportion)
    
    private$dbDir = dbDir
    
    private$data = 
      dataObj$new(mat, private$nme,dbDir,flags, folds = folds,
                 memDir=if(is.null(memDir)) NULL else paste(memDir, private$nme,sep="/"))
    private$type="slow1"
    types_all = getOption("types_all",names(private$data$data))
    names(types_all) = types_all
    batch=.readFlag(flags, "batchsize",0)
    all_v_all = .readFlag(flags,"all_v_all",FALSE)
    one_v_rest = .readFlag(flags,"one_v_rest",FALSE)
    
    varn = getOption("varn",c())
    if(is.null(weights)) stop("data weights need to be defined");
    
    #invisible(lapply(1:length(datas), function(ik) {
     # family = families[[ik]]
        private$data$updateY(d$y,d$weights, preprocessed=preprocessed, family=family, CHECK=TRUE, all_v_all=all_v_all, one_v_rest = one_v_rest)
    private$na_probs_ordered =private$sample_na_weights()
    #  private$sigsdir=paste(dbDir,"fspls_signatures1",sep="/")
      #dir.create(private$sigsdir, recursive=FALSE, showWarnings=FALSE)
     # dims1 = list(private$data$dims()); names(dims1) = private$nme
      #private$sigs=   if(exists("dbConnect") && useDB) sigEnv$new(private$sigsdir,nme,flags, dims1, clear=FALSE) else NULL;
      
    
  },
  #' @description Extracts underlying data for given variables
  #' @param varnames the varnames, obtained from tabulate_variables
  extractData=function(varnames){
    vn= lapply(varnames, function(x) strsplit(x,"\\.")[[1]])
    private$data$extractData(vn, convert=TRUE, adjust=FALSE, includeNA=TRUE)
  },

  #' @description Updates the train object for the kth cross validation.  This is an internal function and should not need to be called by user
  #' @param k cross validation index
  #' @param means_y_k the means to use for y.  Optional, can be internally calculated
  #' @param force whether to force the update, even if previously calculated
  updateTrain=function(k,   means_y_k = NULL, force=FALSE){
    private$data$updateTrain(k,   private$phens,
                             means_y = if(is.null(means_y_k)) private$data$means_y(k) else means_y_k,
                             force=force);
  },
  
  #' @description  This is an internal function and should not need to be called by user
  #' @param comb_filtered a dataframe with selected variables
  #' @param k1 cross validation index
  #' @param expt_id  an experiment id
  calcPvs=function(comb_filtered, k1, expt_id){
    prevs = unique(comb_filtered$prev); names(prevs) = prevs
    
    comb2_new = .merge1_new(lapply(prevs, function(prev){
    
      prev_i2 =private$models[[k1]]$models[[prev]]
        #private$findPrev(comb20, expt_id, var_names, k1);
      comb_ = comb_filtered[comb_filtered$prev==prev,,drop=F] 
      pvs = private$res_inner2(comb_, prev_i2, k1, expt_id);
      
      super$savePvals( pvs, prev_i2$var_names,k1,useCurrVarnames=TRUE)
      pvs
    }))
    ##need to calculate nvar
    if(FALSE &&  .readFlag(flags, "show_pvalue_plots",FALSE) && !angles_only && FALSE){ ## just prints the plot to screen, or to pdf if pdf was specified before running this
      nvar = length(comb_filtered[[1]][[1]][[1]][[1]]$var_names)
      private$angle_plots[[k1]][[nvar]] = try(plot_angle_vs_pv(comb2_new,1, k1))
      
      
      #  if(length(vars_l_todo$todo1)>0){
      
      # }
    }
    comb2_new
  },
  
  #' @description Calculate the angles and pv across multiple phenotypes.  This is an internal function and should not need to be called by user
  #' @param comb20 values from previous iteration
  #' @param phens1 phenotypes being used
  #' @param k1 k1 is the current fold
  #' @param flags list of options
  #' @param expt_id and ID for the experiment (can be 0)
  #' @param vars_l_todo  the variables under consideration
    multiAnglesAndPv=function(comb20,  k1, expt_id, vars_l_todo ){
      phens1 = private$phens;
      flags = private$flags; 
#      self$update(phens, flags, transform_x);
      show_pvalue_plots=.readFlag(flags, "show_pvalue_plots",FALSE) 
  #    angles_only=is.null(ang1)
        #.readFlag(flags, "angles_only",TRUE) 
     # angles_only = is.null(ang1);
      verbose=.readFlag(flags,'verbose',FALSE)
    saveAngles=FALSE
    if(is.null(expt_id)) stop("expt_id is NULL")
    vars_l = vars_l_todo$vars_l
    todo1=vars_l_todo$todo1[[1]]
    incl=todo1$incl
    g_incl = todo1$g_incl
    qq_t = todo1$qq
    nvar = vars_l$nvar[[1]]
    var_inds = 1:nrow(vars_l); names(var_inds) = vars_l$model
    
    comb2_new=invisible( lapply(var_inds, function(i){
      prev_i = vars_l[i,]
    #  prev_i2 = private$models[[k1]]$models[[prev_i$model]]; ##private$findPrev(comb20, expt_id, prev_i$var_names, k1);
     # if(is.null(prev_i2)){
        nmevn = strsplit(prev_i$model,";")[[1]]; names(nmevn) = nmevn
          varnames = if(prev_i$model=="empty") list() else lapply(nmevn, function(xx) strsplit(xx,"\\.")[[1]])
          sumAngle = prev_i$value  
      #}else{
      #      varnames = prev_i2$var_names
      #      sumAngle =sum(prev_i2$angles)
      #}
   
      comb_=private$combinedAngles(varnames, incl, k1,  g_incl, qq_t, sumAngle,
                                   addPlot=show_pvalue_plots, topn = 1e6) 
      if(length(comb_)==0) stop("length zero")
      # return(list(comb_angle1, all_angles));
      
      if(saveAngles) return(comb_)
      #comb_ = private$anglesAndPv(phens, prev_i, incl, k1, g_incl, qq_t, flags,expt_id, saveAngles=saveAngles, verbose=verbose)
      
     comb_
    }))
   #comb2_new = self$calcPvs(comb20,comb2_new, k1, expt_id, angles_only)
    
    
    if(nvar==1){
      private$plot_results[[k1]] = list()
    }
    res_inner1 = comb2_new
    nme_comb = names(res_inner1);names(nme_comb) = nme_comb
    #nme_c1 = nme_comb[[1]]; nme_p1 = names(res_inner1[[nme_c1]])[1] ; ri = res_inner1
    
    comb2_new =   .merge1_new(lapply(nme_comb, function(nme_c1){
      nmesp1 = names(res_inner1[[nme_c1]]);names(nmesp1) = nmesp1
      .merge1_new(lapply(nmesp1, function(nme_p1){
        
        
        .merge1_new(res_inner1[[nme_c1]][[nme_p1]], addName="param") #|> unite("name1",data_type, names, remove=F,sep=".")
        
        
        
      }), addName="transform")
      # cumpv_all= .sumChisq(unlist(lapply(nv, function(nv1)unlist(nv1$pvs_all))))
      
    }), addName="prev")|> 
      unite("partialname", data, names, transform, sep=".", remove=FALSE) |>
      unite("varname", data,names, transform,param,sep="." ,remove=FALSE)  |> 
      unite("model",prev,varname,sep=";", remove=FALSE) 
    comb2_new$model =  gsub("^empty;", "",comb2_new$model)
    comb2_new
  },
  #' clear database. This is only used if you want to clear the database.  Internal function
  #'
  #' @param drop drop the tables instead of clear
  #' @param exclude which tables not to clear
  clear_db=function(drop=FALSE, exclude="vars"){
    if(drop){
      if(!is.null(private$sigs)) private$sigs$drop_all(exclude=exclude)
    }else{
      warning("need to set drop=TRUE if you are sure, this will delete all saved signatures")
    }
    
  },

#' @description plot of angles vs pvalue
#' @param type which transformation to use, default use all
#' @param fold which fold to use
#' @param labelsize size of labels for plots
#' @returns a plot
  plot_angles=function(type=NULL,fold ='full', labelsize=2){
    if(length(private$angle_plots[[fold]])==0) {
      warning("no angle plots, perhaps angles_only is set to TRUE")
      return (NULL)
    }
    names(private$angle_plots[[fold]]) = 1:length(private$angle_plots[[fold]])
    df = .merge1_new(private$angle_plots[[fold]], addName="nvar")
    if(!is.null(type)){
      df = df[grep(type, df$group),,drop=F]
    }
    ggp1= plot_outliers1(df, labelsize=labelsize)
    ggp1
  },
  
  #' @description returns data on trajectory
  #' @returns a dataframe with information to plot trajectory
  get_trajectory=function(){
    plot_results = private$plot_results
    if(length(plot_results)==0) return(NULL)
    
    names(plot_results) = 1:length(plot_results);
    .merge1_new(lapply(plot_results, function(pr){
    
        names(pr) = 1:length(pr)
        pr[[1]]$prev=""
        comb_plot = .merge1_new(pr, addName="nvar");
        comb_plot = comb_plot[comb_plot$func!=random_identifier,,drop=FALSE]
        cumulative=comb_plot$value + comb_plot$sumAngle
        
        sigs = comb_plot$signature; 
        maxsig=as.factor(unlist(lapply(sigs, function(sig1){
          inds1=grep(paste0("^",sig1), comb_plot$signature)
          #    inds1 = inds1[]
          inds1 = inds1[which.min(cumulative[inds1])]
          comb_plot$sig[inds1]
        })))
        comb_plot = comb_plot|>tibble::add_column(cumulative, totalvar = nvar, maxsig)
        comb_plot$nvar = as.numeric(comb_plot$nvar)
        comb_plot
    }), addName="repeat")
  },
  #' get the data types
  #' @param data_nmes a list of names of the data names to include, optional
  #' @param inds a list of positive and negative inds, optional
  #' @param direction a direction object
  #' @param incl a list of variables to include 
  #' @param excl a list of variables to exclude 
  #' @returns an object which is used to specify both directionallity and data types
  data_types=function(
    data_nmes=list(all = names(private$data$data)),
    inds =lapply(data_nmes, function(x) list(pos_inds = c(), neg_inds = c(), max = 1000)),
    direction = lapply(inds, private$data$getDirection),
    incl = c(),
    excl = c()
  ){
#  match(data_nmes,     
    nmes = names(inds); names(nmes) = nmes;
    all = lapply(nmes, function(nme1){
      dt1 = data_nmes[[nme1]];
   
      dir1 = direction[[nme1]]
      max = inds[[nme1]]$max
      if(is.null(max)) max = 1000
      if(is.null(dt1)){
        res =  lapply(data_nmes, function(dt2){
          list(direction = dir1, types = dt2, max = max, excl = excl, incl = incl, nvar=0)
        })
      }else if(is.null(dir1)){ ## use all directions
           res =  lapply(direction, function(dir2){
              list(direction = dir2, types = dt1, max = max, excl = excl, incl = incl, nvar=0)
            })
      }else{
        res = list(list(direction = dir1, types = dt1, max = max, excl = excl, incl = incl, nvar=0))
        #names(res) = nme1
      }
      res
    })
    all1 = unlist(all, recursive=FALSE)
    lapply(all1, function(a1){
      if(length(a1$incl)>0){
       a1$incl=unlist(lapply(a1$types, function(t1) {
          cn =  colnames(private$data$data[[t1]])
          cn[cn%in% a1$incl]
        }))
      }
      if(length(a1$excl)>0){
        a1$excl=unlist(lapply(a1$types, function(t1) {
          cn =  colnames(private$data$data[[t1]])
          cn[cn%in% a1$excl]
        }))
      }
      a1
    })
    
  },
  #' @description split dataset into smaller datasets
  #' @param proportions what proportions to split into
  #' @returns a list of dataH objects with data partiioned according to proportions
 split=function(proportions = c(0.5,0.5)){
   datas = private$data$split(proportions);
   mats = datas$mats;
   ys = datas$ys;
   nme_d = names(mats); names(nme_d) = nme_d
   all_v_all = .readFlag(private$flags,"all_v_all",FALSE)
   one_v_rest = .readFlag(private$flags,"one_v_rest",FALSE)
   dbDir =private$dbDir;
   #nme = nme_d[[1]]
   result = lapply(nme_d, function(nme){
     mat = mats[[nme]]
     y = ys[[nme]]
       dh = dataH$new(mat, y =NULL, y1 = y,   nme=nme, flags=flags,dbDir=dbDir)

     dh1 = dataH$new(NULL,nme=nme, y=NULL, y1=ys[[nme]], family = private$data$family, mat = mat,       dbDir = dbDir, flags=flags, )
         dh1
     
   })
   result
 },
 
 #' @description get the phenotyeps
 #' @returns  phenotypes
  pheno=function(){
    maxpheno=1e9;sep=FALSE; sep_group =FALSE;exclude=NULL; code=NULL; memb=NULL
   res = private$data$pheno(maxpheno=maxpheno, sep=sep, sep_group = sep_group, code = code,memb=memb);
   if(!is.null(exclude)){
     lapply(res, function(res2){
       lapply(res2, function(res1) res1[-grep(exclude,res1)])
     })
   }
   
   res
 },
 #' @description get the dimensions
 #' @returns  dimensions
 dims=function(){
   private$data$dims()
 },
#' @description
#' returns the current folds for k-fold validation
#' 
folds = function(){
#  folds = private$data$folds
#  if(!is.nul(folds)) return(folds)
  incl = as.list(data.frame(private$data$looc$incl))
  lapply(incl[-length(incl)], function(xx) which(!xx))
},
 #' get the nreps
 #' @returns  nreps
 nreps=function(){
   res = 1:ncol(private$data$looc$incl)
   names(res) = 1:length(res)
  
   names(res)[length(res)]="full";
   res
 },


 #' @description update the phenotypes without remaking the entire object. You can provide many phenotypes in the initialisation stage, but only consider a subset in model fitting stage in this way.Must run this before select
 #' @param phens phenotypes
 #' @param flags list of options
 #' @param transform_x transformation object 
#' @param data_types a data_type object
#' @param force whether to force update
#' @param folds folds to update
 update=function(phens=self$pheno()$all, flags=private$flags, transform_x=fromJSON(flags$transform_x), 
                 data_types = self$data_types(), folds = NULL, force=FALSE){
   flags = super$updateExpt(phens, flags, transform_x, data_types);
    verbose=.readFlag(flags,'verbose',FALSE)
   # force=.readFlag(flags,'force',FALSE);
    #flags$transform_x = transform_x;
  #  super$updateExpt(phens, flags)
     private$updateLOOC(folds = folds, verbose=verbose,force=force)
     #if(private$data$looc$nfold!=flags$nfold) 
     
     private$initTrain(verbose=verbose, force=force)
   private$models =lapply(1:private$data$nreps(), function(i){
    model = modelObj$new(i);
    empty  = private$data$makeNextModel(model,NULL,c(),phens,i,1, ypred=NULL, Wall = NULL,
                                        project=project, logpthresh =0)
    
    model
    })
   
   ##updated after updateLOOC
  # nreps1 =self$nreps()
  # nreps = 1:nreps1
  # names(nreps) = nreps
  # nreps
 },
#' @description returns the means_y for the phenotypes
means_y=function(){
  means_y = list();
  nreps = self$nreps()
  for(k in nreps){
    means_y[[k]] = private$data$means_y(k);
  }
  means_y;
},
#' @description returns the counts_y of the phenotyeps
counts_y=function(){
   counts_y = list();
   nreps = self$nreps()
  for(k in nreps){
      counts_y[[k]] = private$data$counts_y(k);
  }
   counts_y;
},
 
#' @description main function for variable selection
#' @param analysis an analysisEnv object
#' @param means_y the means of the phenotypes
 select=function( 
                 analysis =analysisEnv$new(flags=private$flags, dbDir=NULL),
                 means_y = self$means_y()
                              ){#c(y="function(y) y","function(y) y")
   if(is.null(private$phens)) stop("need to update first, use dh$update");
    nreps =self$nreps();
     variables = super$loadVars()
     if(!is.null(variables)) return(variables)
   
   private$angle_plots = lapply(nreps, function(x) list())
   
     variables=lapply(nreps[length(nreps)], function(k1){
     if(getOption("verbose",FALSE)) print(paste("cv",k1,"of",length(nreps)))
     private$select_k(analysis, k1,  means_y_k = means_y[[k1]], force=TRUE)
   })
   maxvars = length(variables[[1]]); minvars = maxvars;
   if(length(nreps)>1){
    variables_cv=lapply(nreps[-length(nreps)], function(k1){
     if(getOption("verbose",FALSE)) print(paste("cv",k1,"of",length(nreps)))
     private$select_k(analysis, k1,  means_y_k = means_y[[k1]], force=TRUE, minvars = minvars, maxvars = maxvars)
               })
    variables = c(variables_cv, variables);
   }
   
   attr(variables, "phens")=private$phens; attr(variables,"transform_x") = private$transform_x; attr(variables, "flags") = private$flags
   
   super$saveVars(variables);
  invisible(variables);
  
 },
 #merge22=function(comb2, vars_l){
#  lapply(vars_l, function(vars_l1){
#      vars_l1$var_names
#  })
# },
 
#' @description provides access to internal storage of phenotype data
#' @param phens list of phenotypes
#' @returns list of matrices
y=function(phens = self$pheno()[[1]]){
  y1 = private$data$y
  out1=.lapply_nme(phens, function(nme) {
   
    y2 = y1[[nme]]
    y2[,colnames(y2) %in% phens[[nme]],drop=FALSE]
  })
  out1
},


#' @description ggplot to visualise predictions
#' @param predictions obtained from extractPredictions method
#' @param evals the evaluation results , which can be NULL
#' @param phens names of the phenotypes
#' @param keep_cv whether to plot the invidivual flods from cross validation
#' @param max_beam the max beam to use
#' @param merge_beam whether to merge across beams
#' @param show which values to show in the prediction plots
#' @returns  a ggplot
plotPredictions=function(predictions=self$predictions,evals=self$evals,
                         phens = private$phens,keep_cv = FALSE, 
                        max_beam=1,
                         merge_beam = FALSE, 
                              show=c("AUC","correlation")
                              ){
  prob=attr(predictions,"prob")
   y = self$y(phens)
 preds= predictions
 families = names(y); names(families) = families;
 if(!is.null(evals)){
     if(!keep_cv ){
       evals = subset(evals, cv_index %in% c("merged","full","avg") )
     }
       evals = subset(evals,  measure %in% show)|> tibble::add_column(knots=0.5, value=0.5)|> tidyr::unite("mid_perc1",measure,mid_perc, sep=":")
   
       evals$model=gsub(";","\n",evals$model);
 

 }
 
 plot_results=lapply(families, function(fam){
   #print(fam)
   transform = if(fam=="binomial"   && !prob) "logit" else "identity";
   family=strsplit(fam,"\\.")[[1]][[1]]
      y1 = y[[fam]]; 
   if(ncol(y1)==0) return(NULL)
   coln = 1:ncol(y1); names(coln) =colnames(y1) 
   chars =  c(strsplit(intToUtf8(47+1:26),"")[[1]],
     strsplit(intToUtf8(96+1:26),"")[[1]],
              strsplit(intToUtf8(64+1:26),"")[[1]])
  
   #nvar = "1"; cv="merged"; beam = 1
   toplot=
   .merge_lapply_nme(preds, "numvars", function(nvar){
     #
       #print(beam)
       p1 = preds[[nvar]]
      if(!keep_cv){
        p1 = p1[names(p1) %in% c("full","merged","avg")]
      }
      .merge_lapply_nme(p1, "cv_index",function(cv){
        #nvars = names(p1); names(nvars) = nvars;
       #l1 = lapply(nvars, function(nvar){ 
        #print(paste(beam,nvar))
        p2 = p1[[cv]]
        p2 = p2[lapply(p2, length)>0]
        beam_inds = 1:min(max_beam,length(p2));names(beam_inds) = beam_inds;
        .merge_lapply(beam_inds, "beam",function(beam){
          modelname=names(p2)[beam]
          if(modelname=="combined") modelname = paste("combined",nvar, sep=":")
          if(cv=="merged") modelname = paste("merged",nvar,beam,sep=":")
       #   print(paste(nvar, cv, beam,fam))
         p3 = p2[[beam]]
           p4 = p3[[fam]]
           
        varname=attr(p3,"variable");  ## also attr(p3,"betas)
        if(is.null(varname))varname = c("",nvar,"","")
         coln1 =colnames(p4); names(coln1) = colnames(p4);
        
         #if(is.null(names(coln1))){
         #names(coln1)=if(ncol(p4) == ncol(y1) && !is.null(colnames(y1))) colnames(y1) else 1:ncol(p4) 
         #}
         if(length(grep("gaussian",fam))>0){
           df = .merge1_new(lapply(coln, function(cn1){
             data.frame(list(prediction=p4[,cn1], value=y1[,cn1], text=""))
             
            # text_df = round(cor(df1$prediction, df1$value,use="pairwise.complete.obs"),2)
            #rbind(df1,data.frame( list(prediction = mean(df1$prediction, na.rm=T), value = mean(df1$value, na.rm=T),text=text_df))) 
           }), addName="pheno")
         }else if(family=="ordinal" && !prob){
           df = .merge1_new(lapply(coln, function(cn1){
             # print(cn1)
             ap =tryCatch({
               getAreaPlot( p4[,cn1], y1[,cn1])
             },error=function(ew){
               return(NULL)
             })
             length(table(y1[,cn1]))
             ap$subpheno = as.character(ap$subpheno);
             ap
           }), addName = "pheno")
  #if(family=="ordinal"){
  #        df$subpheno = as.numeric(ap$subpheno)
  #}
#            subp = sort(unique(as.numeric( df$subpheno)))
#            levs11 = unlist(lapply(1:length(subp), function(j )paste(c(subp1[j], subp1[j]+1), collapse="|")))
#            df$subpheno = factor(df$subpheno, levels = subp, labels=levs11)
#             }
         
         }else if(family=="ordinal"){
           
           df = .merge1_new(lapply(1:length(coln1), function(xi){
             cn1 = as.numeric(strsplit(coln1[[xi]],"\\|")[[1]])
             ap = tryCatch({
               y2 = rep(NA, nrow(y1))
               y2[y1[,1]<=cn1[[1]]] = 1;
               y2[y1[,1]>=cn1[[2]]] = 2
               getAreaPlot( p4[,xi], y2)
             },error=function(ew){
               return(NULL)
             })
             if(is.null(ap)) return(ap)
             ap |> tibble::add_column(pheno = coln1[[xi]])
           }))
         }else if(ncol(y1)==1 && fam!="binomial"){
           coln1 = 1:length(coln1)
           df = .merge1_new(lapply(coln1, function(cn1){
           #  print(cn1)
             ap = tryCatch({
               y2 = ifelse(y1[,1]<as.numeric(cn1), 1, 2)
               getAreaPlot( p4[,cn1], y2)
             },error=function(ew){
               return(NULL)
             })
            ap
           }), addName = "pheno")
         }else{
           
           df = .merge1_new(lapply(coln, function(cn1){
            # print(cn1)
            ap =tryCatch({
               getAreaPlot( p4[,cn1], y1[,cn1])
             },error=function(ew){
               return(NULL)
             })
           ap
           }), addName = "pheno")
          
         }
         if(is.null(df)|| nrow(df)==0) return(NULL)
       # varname
         df1=df |> 
           tibble::add_column(datatype=varname[1],varname=varname[2], model = modelname, transf=varname[3], pow = varname[4] )
       # print(names(df1))
           return(df1)
       })
     })
   })
   if(is.null(toplot)) return(NULL)
   if(is.null(toplot$pheno)) toplot$pheno= toplot$subpheno
   toplot$numvars = as.numeric(toplot$numvars)
   toplot$varname = factor(toplot$varname)
   toplot$model=gsub(";","\n",toplot$model);
   levels = toplot$model[!duplicated(toplot$model)]
   toplot$model= factor(toplot$model, levels=levels)
   #head(toplot)
   toplot$cv_index = factor(toplot$cv_index); levs = levels(toplot$cv_index); names(levs) =levs
   if(family=="ordinal"){
     if(!prob){
       toplot$subpheno = factor(as.numeric(toplot$subpheno),ordered=TRUE)
       toplot$pheno = factor(toplot$subpheno,ordered=TRUE)
     }else{
       
     levs2 = unique(as.character(toplot$pheno));
     toplot$pheno = factor(toplot$pheno, levels=levs2[order(unlist(lapply(levs2, function(xi)as.numeric(strsplit(xi,"\\|")[[1]][1]))))])
     }
  }else{
   toplot$pheno = factor(toplot$pheno,ordered=TRUE)
  }
   #table(toplot$modelname)
   #nvars = unique(toplot$nvar); names(nvars) = nvars
  # modvars = unlist( lapply(modnames, function(x) rev(strsplit(x,";")[[1]])[1]))
  # modlens =  unlist( lapply(modnames, function(x) if(x=="empty") 0 else length(strsplit(x,";")[[1]])))
  # o = order(modlens)
   #modnames = modnames[o]; modvars = modvars[o]; modlens =modlens[o]
   if(nrow(toplot)==0) return(NULL)
   combined = rep("", nrow(toplot)); combined[grep("combined", toplot$modelname)] = "combined"
   toplot1 = toplot|> tibble::add_column(combined  )
  # toplot1 =  toplot |> tibble::add_column(variables= factor(toplot$modelname, levels=modnames, labels = modvars), 
  #                                         nvar =as.numeric(as.character(factor(toplot$modelname, levels=modnames, labels = modlens ))))
  beams = unique(toplot1$beam); names(beams)=beams
    if(length(grep("gaussian",fam))>0){
     plots_all = lapply(levs,function(lev){
       lapply(beams, function(beam){
       ss1 = subset(toplot1, cv_index==lev  & beam==beam)
       ggp2 = ggplot(subset(ss1, text=="") , aes(x =value, y=prediction,color=pheno, shape=beam ))+facet_grid("pheno~numvars")+geom_point()
      if(!is.null(evals)){
       evals2 = subset(evals,cv_index==lev &   family==fam & beam ==beam) 
       ggp2=ggp2+geom_text(data=evals2,mapping = aes(x=knots, y=value, label=mid_perc1),size=4, color="black")
      }
       ggp2+ggtitle(paste("family:",fam,"cv_index:",lev,"beam:",beam));
       
       #+ggplot2::geom_label(data=subset(ss1,text!=""), aes(x=value, y=prediction, color=pheno, label=text))
       })
     })
  
     
   }else{
   #toplot$subpheno
  # pheno = as.numeric(toplot$pheno)
     toplot1$beam = as.numeric(toplot1$beam)
     combined_inds = which(toplot1$modelname=="combined")
     
    # toplot1$beam  = factor(toplot1$beam, levels= beams, labels =chars[1:length(beams)] )
     levs_s = sort(unique(toplot1$subpheno))
     if(length(combined_inds)>0 && length(unique(toplot1$subpheno))==2){
      labels_s = levs_s 
       toplot1$subpheno[combined_inds]=-1* toplot1$subpheno[combined_inds]
       toplot1$subpheno = factor(toplot1$subpheno, levels = sort(unique(toplot1$subpheno)));
       labels_s = c(paste("combined", levs_s), levs_s)
       
       levs_s = c(-levs_s, levs_s)
       toplot1$subpheno = factor(toplot1$subpheno, levels = levs_s, labels=labels_s);
     }else{
     
   toplot1$subpheno = factor(toplot1$subpheno, levels = levs_s);
     }
  # pheno_levs = unique(toplot$pheno);
  
  # toplot1$pheno = factor(toplot1$pheno, levels = pheno_levs)
   #toplot1$modelname=as.numeric(toplot1$modelname)
  toplot1 = toplot1 |> unite(type_varname, "datatype", "varname",sep="::", remove=FALSE)
  dupls = duplicated(toplot1$type_varname)

  toplot1$type_varname = factor(toplot1$type_varname, levels= toplot1$type_varname[!dupls])
   ggp=facet="pheno~model";
 
  if(merge_beam){
    facet="combined~nvar"
  }
  #if(length(table(toplot1$pheno))==1){
    
# facet="beam~modelname";# "beam~type_varname";
  #}
   #toplot1 = toplot |> tidyr::unite("cv_pheno",cv,pheno,sep="_", remove=FALSE)
   plots_all = lapply(levs,function(lev)  {
     
     
     facet=if(lev=="merged") "pheno ~numvars" else "pheno~model";
     
     #if(merge_beam){
     #  facet="combined~numvars"
     #}
     lapply(beams, function(beam){
     toplot2=subset(toplot1, cv_index==lev & beam==beam)
     ggp=ggplot(toplot2, aes(x =knots, y=value,color=subpheno, label=beam, size=counts ))+facet_grid(facet);
                   
    if(length(unique(toplot2$beam))>1){
       ggp= ggp+geom_text(family = "sans")
    }else{
      ggp = ggp+geom_point()
    }
     if(!is.null(evals)){
       evals2 = subset(evals,cv_index==lev &   family==fam & beam==beam) 
       if(family=="ordinal"){
       
         evals2$pheno = factor(evals2$subpheno, levels = levels(toplot2$pheno))
         evals2 = subset(evals2, !is.na(pheno))
       }
      
  evals2$model = factor(evals2$model, levels = levels(toplot2$model))
  evals2 = subset(evals2, !is.na(model))
 #      evals2$model

      ggp=ggp+geom_text(data=evals2,mapping = aes(x=knots, y=value, label=mid_perc1),size=2, color="black")
     }
     
     #ggp+ggtitle(paste(fam,lev,beam));
     ggp+ggtitle(paste(private$nme,"family:",fam,"cv_index:",lev,"beam:",beam))+ scale_x_continuous(transform=transform);
     
     })
   })
   }
    plots_all
   })
 plot_results = plot_results[unlist(lapply(plot_results, length))>0]
  #familys=names(preds[[beam]][[nv]][[cv]]);
  #family = familys[[1]];td=1
  ##beams = names(preds); names()  .merge_lapply_nme
 self$pred_plots = plot_results
invisible(plot_results)
},


#' @description extract the predictions for the fitted models
#' @param all_model obtained from makeAllModels
#' @param cv_index cv_index to use
#' @param max_beam the maximum beam value
#' @param families which families to use
tabulateBetas=function(all_model = self$all_models, cv_index="full", max_beam=10,
                       families = names(private$phens)){
  models_by_len = all_model$models[[cv_index]][-1]
  names(families) = families
  max_len = length(models_by_len)
  res = lapply(models_by_len, function(x){
    
    a1 =  lapply(x[1:min(length(x), max_beam)], function(x1){
     lapply(families, function(family){
        r1 = x1$betas[[family]];
        variable = names(x1$var_names)
        
        cbind(variable, data.frame(r1))|> separate(variable, into = c("type", "var","transform","param"),sep="\\.")
      })
     
    })
    unlist(a1, recursive=FALSE)
  })
  #if(max(unlist(lapply(res, ncol)))==1) res = data.frame(res)
  names(res) = names(models_by_len)
  res
},


#' @description extract the predictions for the fitted models
#' @param all_modelsh fitted models from makeAllModels
#' @param phens the phens to include
#' @param update whether to update object from all_modelsh
#' @param prob return probability
#' @returns  a table with results
extractPredictions=function(all_modelsh = self$all_models,
                            phens = private$phens,
                            update=FALSE,
                            prob=FALSE
                            ){
  if(update) self$update(all_modelsh$phens, all_modelsh$flags, transform_x = all_modelsh$transform_x)
  
  flags = private$flags; transform_x = private$transform_x;
  private$updateLOOC()
    all_models_full = all_modelsh$models#[[mod_nme]]
  d = private$data

  coeffs = all_modelsh$coeffs
  if(is.null(phens)) stop("need to update")
  predictions0= d$extractPredictions(all_models_full, phens, flags,
                                     transform_x = transform_x, prob= prob,coeffs= coeffs,minv=0, maxv=1e6,
                                     merge=TRUE)
 attr(predictions0,"trainedOn")=all_modelsh$trainedOn
 attr(predictions0, "prob")=prob
 self$predictions = predictions0;
    invisible( predictions0) # 
},

#' @description plot all data for selected variables
#' @param variables object returned by fspls.select
#' @param all_types use all types?
#' @param update whether to use attributes from bariables to update this object, default is FALSE
#' @param max_model_length the maximum model length to consider
#' @param order allows for a reordering of variables
#' @param max_beam the maximum beam value
#' @returns  a table with results
plotData=function(variables=self$variables, all_types=FALSE,  update=FALSE,
                  max_model_length=1000, max_beam = 1, order=NULL){
  
  attrs = attributes(variables)
  if(update) self$update(attrs$phens, attrs$flags, transform_x =  attrs$transform_x)
  
#  vars_all=super$integrate(variables, max_model_length=max_model_length, max_beam = max_beam, order=order)
  phens1 = private$phens
  res_df=.lapply_nme(phens1, function(family){
    fam = strsplit(family,"\\.")[[1]][1]
  df4= #.merge1_new( 
   # lapply(private$datas, function(d) 
      private$data$plotData(variables, phens1[names(phens1)==family], all_types=all_types, transform_x = private$transform_x, 
                            violin=violin, assoc=assoc)
               #     addName="dataset")
  if(fam!="multinomial"){
  df4$y = as.numeric(as.character(df4$y))
  }
    df4 = df4|>tibble::add_column(dataset=private$nme);
  #df4$y = factor(df4$y)
 

  df5=df4|> separate(col="pheno",sep="\\.", into=c("family","pheno"),fill="right",extra="drop")
  
  df5
  })
#  self$data_plots = res_df
  invisible(res_df)
  },

#' @description update the weights based on predictions from the model.  Used for iterative reweighting of uncertain samples
#' @param all_models the output of dataH function getAllModels
#' @returns list of auc beta and updated sumdiff of weights used as stopping criteria
updateWeights=function(all_models){
  preds=     self$extractPredictions(all_models, prob=TRUE) ## extract predictions in liability space

  fulls = lapply(preds, function(x) x$full)
  
  pr1 =fulls[[length(fulls)]]
  pr = pr1[[length(pr1)]]
  #calcAUC=TRUE;calcWeights=TRUE;
  auc = private$sample_auc(pr)
  am = all_models$models[[1]]
  betas = (am[[length(am)]]$full$betas[[1]])
  rownames(betas) =  names(am[[length(am)]]$full$var_names)
  mult = private$mult;
  y = self$y()[[1]]
  na_inds = private$na_inds; alt_inds = private$alt_inds; original_inds = private$original_inds
  #pr[[1]][na_inds,]
  #for(kk in 1:ncol(y)){
  #  zero_inds = which(y[,kk]==0)
  #  pr[[1]][zero_inds,kk] = 1-pr[[1]][zero_inds,kk]
  #}
  binom = names(pr)[[1]]=="binomial"
  pr2 = pr[[1]][na_inds,,drop=FALSE]
  if(binom){
    pr2 = cbind(1-pr2, pr2)
     
  }
  private$data$weights[na_inds] =round(pr2[,1]*mult)
    
  for(jk in 1:length(alt_inds)){
    private$data$weights[alt_inds[[jk]]] = round(mult*pr2[,jk+1])
  }

  probs_ordered = private$sample_na_weights()
  diff =(probs_ordered - private$na_probs_ordered)
  private$na_probs_ordered = probs_ordered
  
  list(auc = auc, betas = betas, sumdiff = sum(diff))
},


#' @description return updated y after iterative imputation
#' @returns updated y, updated certainty and indices which were updated
getYNew=function(){
  #predictions =     self$extractPredictions(all_models, liab=TRUE) ## extract predictions in liability space
  #pr =predictions[[1]][[length(predictions[[1]])]]$full
  na_inds = private$na_inds
  mult = private$mult
  w = private$data$weights[private$na_inds]
  for(alt in private$alt_inds){
    w = cbind(w,private$data$weights[alt])
  }
  w =  w/mult
  y = self$y()[[1]]
  if(names(self$y())[[1]]=="binomial"){  ## to make it like multinomial
    y = cbind(1-y,y)
  }
  y2 = apply(y,1,function(v){
    which.max(v)
  })
  y_orig = y2[private$original_inds]
  y2 = y2[private$original_rows]
  y_new=t(apply(w, 1, function(v){
    mv = max(v);
    mv1 = which(v==mv);
    i1 = sample.int(length(mv1),1);
   c(i1, mv)
  }))
  
  y2[na_inds] = y_new[,1]
   
  certainty = rep(1, length(private$original_rows))
  certainty[na_inds] = y_new[,2]
  error_rate = sum(abs(y2[na_inds] - y_orig))/ length(na_inds)
    levs = private$levs
    if(length(levs[[1]])>0){
     y2 =  factor(y2, levels = sort(unique(y2)), labels = levs[[1]])
    }
  list(y=y2, certainty =certainty, na_inds = na_inds, error_rate = error_rate)
},


#updateWeights=function(subphens = self$pheno()[[1]][1]){ ## upweights low count values
#  for(k in 1:length(private$datas)){
#    private$datas[[k]]$updateWeights(subphens)
#  } 
#},

#' @description get data after projection
#' @param varnames varnames
#' @returns projected data after projecting out varnames
getProjectedData=function(varnames){
#  lapply(private$datas, function(d){
  d = private$data
    d$getProjectedData(varnames = varnames);      
 # })
},

#' @description get variance of data
#' @param varnames varnames
#' @returns variance
getVariance=function(varnames){
  d = private$data
    d$getVariance();      
},


#' @description fit models based on variables
#' @param variables list of variables selected by select method
#' @param update whether to automatically update phens, transform_x and flags , default TRUE
#' @returns fitted models
makeAllModels=function(variables,
                       update=FALSE
                       ){
  private$saveVars(variables);
  if(is.null(private$phens)) stop("need to update")
  attrs = attributes(variables);
  if(update) self$update(attrs$phens, attrs$flags, transform_x =  attrs$transform_x)
  useDB = super$useDB;
  flags = private$flags;phens = private$phens;
  verbose=.readFlag(flags,'verbose',FALSE); 
  all_models = super$loadModels();
  if(!is.null(all_models)) return(all_models);
  private$updateLOOC()
  phens = private$phens; flags = private$flags
  d = private$data
  phens1 = phens#[[nmes_inds1]]
  nreps = 1:length(variables); names(nreps) = names(variables)
  if(is.null(variables[['full']])) stop("problem")
  #k=1; nvar=2; beam=1;
  
  all_models_full = lapply(nreps, function(k){
    #print(k)
    vars_n = variables[[k]]
   if(length(vars_n)==0) return(NULL)  
    models = modelObj$new(k);
    nvars=(1:length(vars_n));
    for(nvar in nvars){
      vmat = vars_n[[nvar]]
      for(beam in 1:nrow(vmat)){
        v_beam = vmat[beam,]
        vars2 = lapply(strsplit(v_beam$model,";")[[1]], function(xx) strsplit(xx,"\\.")[[1]])
        if(length(grep(random_identifier, names(vars2)))==0){ ## should not have random variables
        if(verbose) print(paste("nme,k,nvar,beam,vars2:",private$nme,k,nvar,beam, paste(names(vars2), collapse=";")))
          
        d$makeModels(models,phens, vars2,k,beam,  flags=flags)
                          
        }
        
      }
      
    }
   am =  models$separate();
   am;
  })
  all_models_full = all_models_full[unlist(lapply(all_models_full, length))>0]
  if(verbose) print("finished making models")
 pres=
  .merge1_new(lapply(all_models_full, function(all_models){
   .merge1_new(lapply(all_models, function(am){
   .merge1_new(lapply(am, function(am1){
     .merge_lapply_nme(am1$logLiks,"family", function(fam){
       if(length(am1$degsf[[fam]])==0){
         return(       data.frame(list(logLiks=unlist(am1$logLiks[[fam]]))))
       }
       pvs = unlist(am1$pv[[fam]])
       logLiks =unlist(am1$logLiks[[fam]])
       #print(logLiks);
      
       if(length(pvs)==0) pvs = rep(NA, length(logLiks));
       #print(pvs);
       data.frame(list(logLiks=logLiks, 
                       pvs = pvs,
                           degf=  unlist(am1$degsf[[fam]])))
     })
  
   }), addName="model")
  }), addName="nvar")
   }), addName="cv_index")
 
  ## now fit ensemble

 #d1 = private$data

 
  all_modelsh=list(models=all_models_full, flags = flags,
                   phens = phens,  trainedOn=private$nme,
                   transform_x = private$transform_x, pres = pres)
  super$saveModels(all_modelsh);
  #combined_models
  invisible(all_modelsh)
},


#' @description if beam >1 then this provides option for fitting an ensembl model
#' @param all_modelsh output of makeAllModels
#' @param max_model_length the maximum model length to include
#' @param order allows for re-ordering of variables
#' @returns updates all_modelsh to include meta-level coefficients
updateEnsemble=function(all_modelsh){
  all_models_full = all_modelsh$models
  flags =private$flags;
  phens = private$phens
  minv = .readFlag(flags,"min",0); maxv = .readFlag(flags,"max",1e6)
  preds=  private$data$extractPredictions(all_models_full,private$phens, flags, 
                                          coeffs = NULL, 
                                          transform_x =  private$transform_x, prob= FALSE, merge=FALSE,
                                          minv=minv,maxv=  maxv
  )
  
  coeffs = private$data$fitEnsemble(preds, phens);
  
  if(inherits(coeffs,"try-error")) {
    warning(coeffs);
    coeffs = NULL;
  }
all_modelsh$coeffs = coeffs;
self$all_models = all_modelsh;
 invisible(all_modelsh)
  
},

#' @description evaluate the fit of models
#' @param predictions from extractPredictions method
#' @param update whether to automatically update phens, transform_x and flags , default TRUE
#' @returns evaluation of models
evaluate=function(predictions=self$predictions){ ## different folds with same variables
#  if(update) self$update(all_modelsh$phens, all_modelsh$flags, transform_x =  fromJSON(all_modelsh$flags$transform_x))
  flags = private$flags; phens = private$phens;
 phens = private$phens
 trainedOn = attr(predictions,"trainedOn");
  eval2 =  private$data$evaluate(predictions, phens,flags, verbose=verbose) 
  if(is.null(eval2)) return(NULL)

 
  eval4 = eval2  |> 
   tibble::add_column(data=private$nme, trainedOn=trainedOn) |>
     tibble::add_column(variable= unlist(lapply(eval2$model, function(x){
    if(x=="cv" || x=="") return("");
    x1 =rev(strsplit(x,";")[[1]])[1]
    x1
  })))
  eval4$variable[is.na(eval4$variable)]=""
  eval5 = eval4 |> tidyr::separate("variable", sep="\\.", into=c("type","variable","func","param"),remove=TRUE)|>
    tibble::add_column(mid_perc = round(eval4$mid*100,1),  combined = ifelse(eval4$beam=="combined",TRUE,FALSE))
  #|>
   #            tibble::add_column(combined = eval4$beam=="combined") |>
      
  super$saveEval(eval5);
  
  invisible(eval5) 
}
    
)
)
  
