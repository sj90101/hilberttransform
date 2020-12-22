testpht0 - uses chebfun for adaptive refinement

testpht1 - use adapchunk1 for adaptive refinement, adappht1 simple smooth quadrature
           right now the best one in terms of both accuracy and speed.

testpht2 - use adapchunk2 for adaptive refinement, where the level restriction
           property is added on top of adapchunk1, use singular and nearly singular
	   quadrature in adappht2. Right now about the same accuracy as adappht1, but
           much slower.
           
The ultimate problem may lie on adaptive refinement. Right now adaptive refinement
will lead to the error "too many chunks" if the precision is set too high, say 1e-13.
The forever refinement seems to occur at the point closest to the pole.
