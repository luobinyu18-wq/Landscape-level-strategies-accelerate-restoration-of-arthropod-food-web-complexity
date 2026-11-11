#!/usr/bin/env Rscript



suppressPackageStartupMessages(library(readxl))
suppressPackageStartupMessages(library(grid))

arg_file <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script_path <- normalizePath(gsub("~+~", " ", sub("^--file=", "", arg_file[1]), fixed=TRUE))
project_dir <- dirname(dirname(script_path))
args <- commandArgs(TRUE)
input <- if (length(args)) args[1] else file.path(project_dir, "inputs", "Feeding_relationships.xlsx")
out <- file.path(project_dir, "figures")
tables <- file.path(project_dir, "data")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
dir.create(tables, showWarnings = FALSE, recursive = TRUE)

raw <- read_excel(input, sheet = "Sheet1", col_names = FALSE, .name_repair = "minimal")
stopifnot(nrow(raw) == 62, ncol(raw) == 16)
species <- as.character(unlist(raw[2, 2:16]))
plants <- as.character(raw[[1]][3:62])
vals <- as.matrix(raw[3:62, 2:16])
storage.mode(vals) <- "numeric"
stopifnot(all(is.na(vals) | vals == 1), !anyDuplicated(plants), !anyDuplicated(species))

links <- which(!is.na(vals) & vals == 1, arr.ind = TRUE)
groups <- rep(c("Heteroptera", "Cicadellidae", "Orthoptera", "Curculionidae", "Chrysomelidae"), each = 3)
group_cols <- c(Heteroptera = "#C85A57", Cicadellidae = "#4B85AF", Orthoptera = "#BA9635",
                Curculionidae = "#5C9673", Chrysomelidae = "#8D6AA8")

genus_family <- c(Poa="Poaceae", Elymus="Poaceae", Kobresia="Cyperaceae", Carex="Cyperaceae",
  Anaphalis="Asteraceae", Aster="Asteraceae", Leontopodium="Asteraceae", Ligularia="Asteraceae",
  Saussurea="Asteraceae", Taraxacum="Asteraceae", Potentilla="Rosaceae",
  Gentiana="Gentianaceae", Gentianopsis="Gentianaceae", Halenia="Gentianaceae",
  Plantago="Plantaginaceae", Veronica="Plantaginaceae", Astragalus="Fabaceae", Tibetia="Fabaceae",
  Polygonum="Polygonaceae", Ranunculus="Ranunculaceae", Lamiophlomis="Lamiaceae",
  Trigonotis="Boraginaceae", Pedicularis="Orobanchaceae", Lancea="Mazaceae")
family_cols <- c(Poaceae="#4477AA", Cyperaceae="#44AA99", Asteraceae="#CCAA55", Rosaceae="#CC6677",
  Gentianaceae="#AA4499", Plantaginaceae="#88BBCC", Fabaceae="#447744", Polygonaceae="#CC8844",
  Ranunculaceae="#999933", Lamiaceae="#7766AA", Boraginaceae="#6699CC", Orobanchaceae="#888888",
  Mazaceae="#BB8899")

edges <- data.frame(plant=plants[links[,1]], herbivore=species[links[,2]],
  herbivore_group=groups[links[,2]], value=1L, source_cell=paste0(LETTERS[links[,2]+1], links[,1]+2))
edges$plant_family <- unname(genus_family[sub(" .*", "", edges$plant)])
stopifnot(!anyNA(edges), nrow(edges)==114)
plant_nodes <- unique(edges[c("plant", "plant_family")])
plant_nodes$source_order <- match(plant_nodes$plant, plants)
plant_nodes <- plant_nodes[order(match(plant_nodes$plant_family, names(family_cols)), plant_nodes$source_order),]
plant_nodes$n_links <- as.integer(table(factor(edges$plant, levels=plant_nodes$plant)))
consumer_nodes <- data.frame(herbivore=species, herbivore_group=groups,
  n_links=as.integer(table(factor(edges$herbivore, levels=species))))
stopifnot(nrow(plant_nodes)==35, nrow(consumer_nodes)==15,
          sum(plant_nodes$n_links)==114, sum(consumer_nodes$n_links)==114)

write.csv(edges, file.path(tables, "Recorded_feeding_links.csv"), row.names=FALSE, na="")
write.csv(plant_nodes, file.path(tables, "Plant_nodes.csv"), row.names=FALSE, na="")
write.csv(consumer_nodes, file.path(tables, "Herbivore_nodes.csv"), row.names=FALSE, na="")
write.csv(data.frame(plant=plants, recorded_links=rowSums(!is.na(vals) & vals==1),
  shown_in_sankey=plants %in% plant_nodes$plant), file.path(tables,"Source_row_coverage.csv"), row.names=FALSE)


plot_edges <- edges
stopifnot(nrow(plot_edges)==114, all(plot_edges$value==1),
          all(table(consumer_nodes$herbivore_group)==3))


unit_height <- 0.0036
layout_nodes <- function(n_links, category, gap, group_gap) {
  extra <- c(ifelse(head(category,-1)!=tail(category,-1), group_gap, 0), 0)
  gaps <- c(rep(gap, length(n_links)-1), 0) + extra
  heights <- n_links * unit_height
  top <- (1 + sum(heights) + sum(gaps))/2
  ymax <- ymin <- numeric(length(heights))
  for (i in seq_along(heights)) {
    ymax[i] <- top; ymin[i] <- top-heights[i]; top <- ymin[i]-gaps[i]
  }
  data.frame(ymin, ymax, mid=(ymin+ymax)/2)
}
plant_nodes <- cbind(plant_nodes, layout_nodes(plant_nodes$n_links, plant_nodes$plant_family, .012, .006))
consumer_nodes <- cbind(consumer_nodes,layout_nodes(consumer_nodes$n_links,consumer_nodes$herbivore_group,.027,.026))
plot_edges$pi <- match(plot_edges$plant, plant_nodes$plant)
plot_edges$ci <- match(plot_edges$herbivore, consumer_nodes$herbivore)
plot_edges <- plot_edges[order(plot_edges$pi, plot_edges$ci),]
plot_edges$source_top <- plot_edges$target_top <- numeric(nrow(plot_edges))
for (i in seq_len(nrow(plant_nodes))) {
  ix <- which(plot_edges$pi==i)
  plot_edges$source_top[ix] <- plant_nodes$ymax[i] - c(0,head(cumsum(plot_edges$value[ix]),-1))*unit_height
}
for (i in seq_len(nrow(consumer_nodes))) {
  ix <- which(plot_edges$ci==i)
  ix <- ix[order(plot_edges$pi[ix])]
  plot_edges$target_top[ix] <- consumer_nodes$ymax[i] - c(0,head(cumsum(plot_edges$value[ix]),-1))*unit_height
}
stopifnot(all(aggregate(value~pi,plot_edges,sum)$value==plant_nodes$n_links),
          all(aggregate(value~ci,plot_edges,sum)$value==consumer_nodes$n_links))

width_in <- 14.3; height_in <- 7.3
plot_left <- .45; plot_width <- 13.1

x_map <- function(y) plot_left+(1-y)*plot_width
txt <- function(label,x,y,size=11,col="#252525",fontface="plain",just="left",rot=0) {
  grid.text(label,unit(x,"inches"),unit(y,"inches"),just=just,rot=rot,
            gp=gpar(fontfamily="Helvetica",fontsize=size,col=col,fontface=fontface))
}
rect <- function(x0,x1,y0,y1,col) {
  grid.rect(unit((x0+x1)/2,"inches"),unit((y0+y1)/2,"inches"),
    width=unit(x1-x0,"inches"),height=unit(y1-y0,"inches"),gp=gpar(fill=col,col=NA))
}
draw_figure <- function() {
  grid.newpage()
  source_y <- 3.40; target_y <- 6.18
  t <- seq(0,1,length.out=100)
  smooth <- 3*t^2-2*t^3
  by <- source_y + (target_y-source_y)*t
  for (k in seq_len(nrow(plot_edges))) {
    edge <- plot_edges[k,]
    top <- edge$source_top+(edge$target_top-edge$source_top)*smooth
    low <- top-unit_height*edge$value
    grid.polygon(unit(x_map(c(top,rev(low))),"inches"),unit(c(by,rev(by)),"inches"),
      gp=gpar(fill=adjustcolor(family_cols[[edge$plant_family]],alpha.f=.44), col=NA))
  }
  for (i in seq_len(nrow(plant_nodes))) {
    node <- plant_nodes[i,]
    rect(x_map(node$ymax),x_map(node$ymin),source_y-.13,source_y,family_cols[[node$plant_family]])
    label <- if (grepl(" sp\\.$", node$plant)) {
      bquote(italic(.(sub(" sp\\.$","",node$plant)))~"sp.")
    } else node$plant
    txt(label,x_map(node$mid),source_y-.24,10.4,
      fontface=if(is.character(label)) "italic" else "plain",just="right",rot=60)
  }
  for (i in seq_len(nrow(consumer_nodes))) {
    node <- consumer_nodes[i,]
    rect(x_map(node$ymax),x_map(node$ymin),target_y,target_y+.13,group_cols[[node$herbivore_group]])
  }
  for (g in names(group_cols)) {
    nd <- consumer_nodes[consumer_nodes$herbivore_group==g,]
    left <- x_map(max(nd$ymax)); right <- x_map(min(nd$ymin))
    grid.lines(unit(c(left,left,right,right),"inches"),
      unit(c(target_y+.25,target_y+.32,target_y+.32,target_y+.25),"inches"),
      gp=gpar(col=group_cols[[g]],lwd=1.1))
    txt(g,(left+right)/2,target_y+.54,12,col=group_cols[[g]],just="centre")
  }
  txt("Plant family",.44,1.20,11,fontface="bold")
  for (i in seq_along(family_cols)) {
    col <- (i-1) %% 5; row <- (i-1) %/% 5
    x <- 1.74+col*2.44; y <- 1.20-row*.285
    rect(x,x+.11,y-.047,y+.047,unname(family_cols[i]))
    txt(names(family_cols)[i],x+.20,y,10.6)
  }
  txt("Each herbivore group contains three separate species nodes; each ribbon represents one recorded feeding relationship.",.44,.20,10.2,col="#555555")
}

pdf_file <- file.path(out,"Herbivore_plant_sankey.pdf")
pdf(pdf_file, width=width_in, height=height_in, family="Helvetica", onefile=TRUE, useDingbats=FALSE)
draw_figure(); dev.off()
ragg::agg_png(file.path(out,"Herbivore_plant_sankey.png"),width=width_in,height=height_in,units="in",res=360)
draw_figure(); dev.off()
ragg::agg_png(file.path(out,"Herbivore_plant_sankey_preview.png"),width=width_in,height=height_in,units="in",res=125)
draw_figure(); dev.off()
writeLines(capture.output(sessionInfo()),file.path(project_dir,"sessionInfo.txt"))
cat("Verified:",nrow(edges),"positive links;",nrow(plant_nodes),"linked plants;",
    length(unique(plant_nodes$plant_family)),"plant families;",nrow(consumer_nodes),"herbivores.\n")
cat("Saved",pdf_file,"\n")
