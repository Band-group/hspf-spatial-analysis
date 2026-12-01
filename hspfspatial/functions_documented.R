#' Create and save manuscript Figure 1 panels showing HbS predictions and Plasmodium falciparum sampling data.
#'
#' @description
#' Create and save manuscript Figure 1 panels showing HbS predictions and Plasmodium falciparum sampling data.
#'
#' @param datasource Label describing the data source.
#'
#' @param pfpt Spatial Plasmodium falciparum sampling-point data.
#'
#' @param xyt Spatial observation data.
#'
#' @param hbsraster Raster of HbS predictions.
#'
#' @param border Spatial country or continent boundary polygons.
#'
#' @param river Spatial river data.
#'
#' @param lake Spatial lake data.
#'
#' @param scicopalette Name of the scico colour palette.
#'
#' @param savepath Directory in which output files are written.
#'
#' @param myheight Output figure height.
#'
#' @param mywidth Output figure width.
#'
#' @param myproj Map projection identifier.
#'
#' @param allele Optional allele name used in labels and output filenames.
#'
#' @return The result produced by the function.
#'
fig1.plot <- function(datasource,pfpt,xyt,hbsraster,border,river,lake,
                      scicopalette,savepath,myheight=myheight,mywidth=mywidth,myproj=NA,allele=NULL) {
    
    if (myproj=='mollweide'){
      mycrs <- "+proj=moll +lon_0=0 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs"
    }
    if (myproj=='robinson'){
      mycrs <- "+proj=robin +lat_0=0 +lon_0=0 +x0=0 +y0=0"
    }
    if (is.na(myproj)){
      mycrs <- "+proj=longlat +datum=WGS84 +no_defs"
    }
       
    #Fig1a (HbS)
    wsf <- st_as_sf(xyt)
    wsf$Prevalence <- wsf$S/wsf$N
    wsf$Samples <- log(wsf$N)
    wsf_af <- wsf[border,]
    myshape <- c("original" = 21, "extended" = 24)
  
  fig1apfpt <- pfpt 
  fig1apfpt$lon <- fig1apfpt@coords[,1]
  fig1apfpt$lat <- fig1apfpt@coords[,2]
  fig1apfpt <- st_as_sf(fig1apfpt)
  fig1apfpt <- fig1apfpt[border,]
  relevantctry <- border[fig1apfpt,]
  #We clip the HbS raster map prediction to extent computed from Shapefiles_load.R
    #very slow
    hbsclip <- raster::mask(raster::crop(hbsraster,HbSpredextent),HbSpredextent)
    #faster approach (function in Functions.R)
    hbsclip <- fast_mask(ras = hbsraster, mask = HbSpredextent, inverse = FALSE, updatevalue = NA)
    mybreaks <- c(0.0005,seq(0.025,0.2,0.025))
    mylabels <- c(paste0("NA or < 5\u2030"),"2.5%","5%","7.5%","10%","12.5%","15%","17.5%","20%")
    #myvalues <- c(0,seq(0.025,0.2,0.025))
    #mycol <- pals::ocean.balance(length(mybreaks)-1)
    mycol <- greyredyellowpal(2,3,(length(mybreaks)-1-2-3))
    
    fig1a <- ggplot()+ 
    #replace the line below with the second line below to show all continents (to be tested)
    geom_sf(data=border,fill=mycol[1],col="transparent",linewidth=0.5)+ 
    ggspatial::layer_spatial(hbsclip,aes(fill= after_stat(band1)),alpha=0.75) +
    #scico::scale_fill_scico(palette = 'tokyo',breaks = scales::breaks_extended(10),na.value = NA)+   
    scale_fill_gradientn(colours=c("grey80", "grey20", "red2", "yellow"),
    labels = mylabels, breaks = mybreaks,na.value = NA)+  
    ggspatial:: annotation_spatial(wsf_af, aes(fill = Prevalence, shape = Dataset),color='grey90', alpha = 0.95) +
    #scale_fill_gradientn(colours=mycol,labels = mylabels, breaks = mybreaks,na.value = NA)+  
    scale_shape_manual(values = myshape, name = "HbS dataset") +
    ggspatial:: annotation_spatial(border,fill="transparent",col="grey90",linewidth=0.5)+ 
   # geom_sf(data=relevantctry, fill = "transparent", col = 'grey15',linewidth=0.5) +
     cowplot::theme_minimal_grid()
   #save legend separately 
    fig1awithlegend <- fig1a + 
    theme(legend.position='bottom',
            legend.key.width = unit(0.75,'cm'),
            legend.key.height = unit(0.5,'cm'),
            axis.title=element_blank(),
            legend.title = element_text(size = 12), 
            legend.text = element_text(size = 9),
            #legend.title =element_blank(),
            legend.margin = unit(0.2, 'cm'),#reduce space between legends (vertical space)
            legend.direction = "horizontal"
          #  plot.title=element_text(hjust=0.5),
    )+
    guides(fill=guide_legend(title="HbS allele frequency",title.position="top",
            override.aes = list(alpha = 0.85),order=1),
            shape=guide_legend(override.aes = list(alpha = 1,size = 2.5,col='black',order=2)))

      legendfig1a <- ggpubr::get_legend(fig1awithlegend)  
      legendfig1a <- ggpubr::as_ggplot(legendfig1a)
      fig1a <- fig1a + coord_sf(crs = mycrs) +
      theme(legend.position = "none",plot.background = element_rect(fill = "#BFD5E3"))
       #panel.grid.major = element_line(color=gray(.65),linewidth=0.35),
       #panel.border = element_rect(color=gray(.65),linewidth=0.35, fill = NA))
   
    ggsave(paste0(savepath,"/fig1a.pdf"),fig1a,width = mywidth,height = myheight)
    ggsave(paste0(savepath,"/fig1a.svg"),fig1a,width = mywidth,height = myheight)
    ggsave(file=paste0(savepath,"/legendfig1a.pdf"),legendfig1a, width = 12, height = 6)
    ggsave(file=paste0(savepath,"/legendfig1a.svg"),legendfig1a, width = 12, height = 6)

    #Fig 1b (Pf)
    fig1b.plot(pfpt,border,scicopalette,savepath,allele=NULL,
               myheight=myheight,mywidth=mywidth,myproj=NA)   

     return(message(paste0('Manuscript fig.1a and 1b (based on ',datasource, ') saved in ', savepath)))
  }
  



