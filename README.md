# McCabe-Theile
McCabe Theile solver 

  Python:
  McCabeTheile(float alpha, float xD, float xB, float zF,float q, float R)

  Result = dict(
      int    num_stages,
      int    feed_stage,
      float  R_min,
      list   stages,         # [(float x, float y), ...]
      tuple  intersection,   # (float x, float y)
  )

  -----------
  
  C++:
  mct::solve({double alpha, double xD, double xB, double zF,double q, double R})

  mct::Result {
      int                                num_stages,
      int                                feed_stage,
      double                             R_min,
      std::vector<std::pair<double,double>>  stages,
  }
