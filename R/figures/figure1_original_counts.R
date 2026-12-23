# Transcription of the published flow diagram for layout only.
# Counts are from manuscript_3.0.docx, not a fresh query. See sql/*/cohort_flow_counts.sql.
library(grid)
out <- file.path(Sys.getenv("SOFA2_PROJECT_ROOT","."),"outputs/manuscript_figures_v3")
dir.create(out,showWarnings=FALSE,recursive=TRUE)
left <- c(94458,42728,5164,23392,10531)
right <- c(200859,102230,17697,46451,21844,1200)
stopifnot(left[1]-sum(left[-1])==12643, right[1]-sum(right[-1])==11437)
draw_column <- function(x,counts,lab,last,shade) {
  y <- seq(.915,.085,length.out=length(lab)+1)
  h <- if(length(lab)==5) .112 else .096
  for(i in seq_along(y)){
    edge <- i==1 || i==length(y)
    grid.roundrect(x,y[i],width=.45,height=h,r=unit(2,"mm"),
                   gp=gpar(fill=if(edge) shade else "white",col="#303030"))
    msg <- if(i==length(y)) last else paste0(lab[i],"\nn = ",format(counts[i],big.mark=","))
    grid.text(msg,x,y[i],gp=gpar(fontface=if(edge) 2 else 1,fontsize=10,lineheight=1.05))
    if(i<length(y)) grid.lines(x=c(x,x),y=c(y[i]-h/2,y[i+1]+h/2),
          arrow=arrow(type="closed",length=unit(1.7,"mm")))
  }
}
pdf(file.path(out,"Figure1.pdf"),width=10,height=7.5)
grid.newpage()
common <- c("Excluded: age <=65 years or missing age",
            "Excluded: repeated ICU admission in same hospitalization",
            "Excluded: ICU length of stay <48 h")
draw_column(.255,left,c("MIMIC-IV v3.1 ICU admissions screened",common,
 "Excluded: did not meet Sepsis-3 within 0-48 h after ICU admission"),
 "Final MIMIC-IV development cohort\nn = 12,643 ICU admissions\n(11,138 patients)","#DCEBF5")
draw_column(.745,right,c("eICU-CRD v2.0 ICU admissions screened",common,
 "Did not meet adult sepsis-source definition after filters",
 "Missing or out-of-window sepsis timing"),
 "Final eICU-CRD validation cohort\nn = 11,437 ICU admissions","#CEDCF1")
dev.off()
