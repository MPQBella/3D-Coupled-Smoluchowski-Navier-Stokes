      subroutine matrix_N1_drift_diffusion(Q,Dr,ux,uy,uz,vx,vy,vz,wx,wy,wz)

      implicit none
  
      double precision Dr
      double precision ux, uy, uz
      double precision vz, vy, vx
      double precision wx, wy, wz
      
      double precision Q(6,6)
      
      double precision a, b, c, d, e, f
      
      double precision s3, s5, s15
      
      a = ux - vy
      b = ux + vy - 2*wz
      c = uy + vx
      d = uy - vx
      e = uz + wx
      f = vz + wy
      
      s3 = sqrt(3d0) ; s5 = sqrt(5d0) ; s15 = sqrt(15d0)

      Q = -transpose(reshape((/ &

      0d0    ,  0d0          ,  0d0                  ,  0d0             ,  0d0                  ,  0d0          , &

     -s15*a/5, -b/7 + 6*Dr   ,  (5*uz-2*wx)/7        ,  s3*a/7          , -(5*vz-2*wy)/7        , -d            , &

      s15*e/5, -(2*uz-5*wx)/7, -(ux-2*vy+wz)/7 + 6*Dr,  s3*(4*uz-3*wx)/7, -(5*uy-2*vx)/7        , -(2*vz-5*wy)/7, &

      s5*b/5 ,  s3*a/7       , -s3*(3*uz-4*wx)/7     ,  b/7 + 6*Dr      , -s3*(3*vz-4*wy)/7     ,  s3*c/7       , &
 
      s15*f/5,  (2*vz-5*wy)/7,  (2*uy-5*vx)/7        ,  s3*(4*vz-3*wy)/7,  (2*ux-vy-wz)/7 + 6*Dr, -(2*uz-5*wx)/7, &

     -s15*c/5,  d            ,  (5*vz-2*wy)/7        ,  s3*c/7          ,  (5*uz-2*wx)/7        , -b/7 + 6*Dr     &

      /), shape(Q)))

      endsubroutine matrix_N1_drift_diffusion
