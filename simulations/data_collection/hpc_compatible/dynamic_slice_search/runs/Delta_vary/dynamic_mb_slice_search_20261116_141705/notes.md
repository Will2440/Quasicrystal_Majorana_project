Ran this over the same full Delta range as above, but reversed t1 and t2 to give rho=1.0/1.5<1 to see what happened...

Came out identical, up to some change in perhaps how the algorithm was able to extract gaps. (I do want to check that this algorithm is reproducible across runs!)

This is puzzling and I'm inspecting the algo pipeline to see if the nuance is lost anywhere.

This obviously inverts the value of rho=t2/t1, and also does change the overall QC makup since the generating slope converges on the ratio of t2s to t1s in the QC, so they are not the same scale, but they are the same overall QC strucutre. I would expect something liek the overall boundary pattern to be the same but scaled in 'energy' i.e. manifesting as gaps appearing scaled on the Delta axis relative to each other.

For now, the next run is on the silver ratio to compare. I will later want to run on other values of rho (once the rho inversion issue is resolved satifactorily).