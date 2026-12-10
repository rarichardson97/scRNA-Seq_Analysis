b_panels <- list(
  b.b1 = list( #B-1 cells
    pos = c("Spn", "Itgam", "Cd5", "Arid3a",              #B-1 check
            "Cd19", "Cd79a", "Cd79b"),                    #B cell confirm
    neg = c("Ighd", "Fcer2a", "Cd93", "Cd3e")             #Not B-1
  ),
  b.t1 = list( #T1 Cells
    pos = c("Cd93", "Cd24a",                              #Transitional check
            "Rag1", "Rag2", "Myb",                        #T1 check
            "Cd19", "Cd79a", "Cd79b"),                    #B cell confirm
    neg = c("Fcer2a", "Cr2", "H2-Aa", "H2-Ab1", "Myc",    #not T2 or T3
            "Ighd", "Sell")                               #not Naive/FO
  ),
  b.t2 = list( #T2 cells
    pos = c("Cd93", "Cd24a",                              #Transitional Check 
            "Fcer2a", "Cr2",                              #T2 or T3 Check
            "Ighd", "Sell", "H2-Aa", "H2-Ab1",            #T2 or T3 (Lower = T2)
            "Cd19", "Cd79a", "Cd79b"),                    #B cell confirm
    neg = c("Rag1", "Rag2", "Myb",                        #Not T1
            "Cd1d1", "Cd9",                               #Not MZ
            "Spn", "Cd5")                                 #Not B-1
  ),
  b.t3 = list(   # T3 cells: T3 differs from T2 mainly by lower IgD/Sell
    pos = c("Cd93", "Fcer2a",                             #Transitional Check
            "Ighd", "Sell", "H2-Aa", "H2-Ab1",          #T2 or T3 (Higher = T3)
            "Cd19", "Cd79a", "Cd79b"),                    #B cell confirm
    neg = c("Cd24a",                                      #Not T2
            "Rag1", "Rag2",                               #Not T1 
            "Cd1d1", "Cd9",                               #Not MZ
            "Spn", "Cd5")                                 #Not B-1                               
  ),
  b.mz = list( #marginal zone b cells
    pos = c("
            Cr2", "Cd1d1", "Cd9", "Cd36", "Dtx1",        #MZ Check
            "Cd19", "Cd79a", "Cd79b"),                    #B cell confirm
    neg = c("Cd93", "Fcer2a",                             #Not Transitional
            "Ighd", "Sell")                               #Not Naive/FO
  ),
  b.fo = list( #Folicular/Naive cells
    pos = c("Ighd", "Sell", "Fcer2a", "Cr2", "Ccr7",      #FO Check
            "H2-Aa", "H2-Ab1",
            "Cd19", "Cd79a", "Cd79b"),                    #B cell confirm
    neg = c("Cd93", "Cd24a", "Rag1", "Rag2",              #Not Transitional
            "Cd9", "Cd1d1",                               #Not MZ
            "Cd69", "Nr4a1",                              #Not ACT
            "Spn", "Cd5")                                 #not B-1
  ),
  b.gc = list( #germinal center cells (centrocytes + centroblasts together)
    pos = c("Bcl6", "Aicda", "S1pr2", "Fas", "Gcsam",     #GC Check
            "Rgs13", "Mef2b", "Top2a", 
            "Cd83", "Cd86",                               #GC.CC Check 
            "Cxcr4", "Foxo1", "Mki67",                    #GC.CB Check 
            "Cd19", "Cd79a", "Cd79b"),                    #B cell confirm
    neg = c("Ighd", "Fcer2a",                             #Not FO/Naive
            "Cd38", "Cr2",                                #Not MZ 
            "Cd93", "Cd24a",                              #Not Transitional
            "Prdm1", "Sdc1", "Jchain")                    #Not PB/PC
  ),
  b.act = list(   # activated B cells
    pos = c("Cd69", "Cd83", "Myc", "Nr4a1", "Egr1",       #ACT Check 
            "Egr2", "Irf4", "Nfkbia", "Nfkbid", 
            "Tnfaip3", "Bcl2a1b", "Mif",
            "Cd19", "Cd79a", "Cd79b"),                    #B cell confirm
    neg = c("Bcl6", "Aicda", "S1pr2", "Gcsam",            #Not GC
            "Prdm1", "Sdc1", "Jchain",                    #Not PB/PC
            "Cd93", "Cd24a",                              #Not Transitional
            "Spn", "Cd5")                                 #not B-1                              
  ),
  b.act.ifn = list(   # IFN activated B cells
    pos = c("Ifit3", "Usp18", "Irf7", "Ifit2", "Ifit1",   #ACT.IFN Check 
            "Osal1", "Stat1", "Stat2",
            "Cd19", "Cd79a", "Cd79b"),                    #B cell confirm
    neg = c("Bcl6", "Aicda", "S1pr2", "Gcsam",            #Not GC
            "Prdm1", "Sdc1", "Jchain",                    #Not PB/PC
            "Cd93", "Cd24a",                              #Not Transitional
            "Spn", "Cd5")                                 #not B-1             
    ),
    b.pb = list( #plasmablasts
    pos = c("Prdm1", "Irf4", "Xbp1", "Sdc1", "Tnfrsf17",  #PB Check 
            "Jchain", "Mzb1", "Sec11c", "Ssr3", "Derl3", 
            "Hsp90b1", "Fkbp11",
            "Cd79a", "Cd79b"),                            #B cell confirm
    neg = c("Pax5", "Ms4a1", "Cd19", "Cd22",              #Not PreGC  
            "H2-Aa", "H2-Ab1", "Ighd","Fcer2a")           #Not FO/Naive
  ),
  t = list( #T cell check
    pos = c("Cd3e", "Cd3d", "Cd3g", "Trac", "Cd4",        #T cell Check 
            "Cd8a", "Cd8b1"),
    neg = c("Cd19", "Cd79a", "Cd79b")                     #Not B cell
  ),
  rpm = list( #red pulp macrophage check
    pos = c("Vcam1", "C1qc", "C1qa", "Slc40a1"),           #RP Macro Check
    neg = c("Cd19", "Cd79a", "Cd79b",                     #Not B cell
            "Cd3e", "Cd3d", "Cd4", "Cd8a")                #Not T cell
    
  )
)
