SUBROUTINE DGEESX_BV(jobvs, sort, select, sense, n, a, ad, lda, sdim, &
                     wr, wrd, wi, wid, vs, vsd, ldvs, rconde, rcondv, &
                     work, workd, lwork, iwork, liwork, bwork, info, ndir)
  IMPLICIT NONE
  CHARACTER, INTENT(IN) :: jobvs, sort, sense
  INTEGER, INTENT(IN) :: n, lda, ldvs, lwork, liwork, ndir
  INTEGER, INTENT(OUT) :: sdim, info
  DOUBLE PRECISION, INTENT(OUT) :: rconde, rcondv
  DOUBLE PRECISION, INTENT(IN) :: a(lda, *)
  DOUBLE PRECISION, INTENT(OUT) :: ad(ndir, lda, n), wr(*), wi(*), vs(ldvs, *)
  DOUBLE PRECISION, INTENT(IN) :: wrd(ndir, n), wid(ndir, n), vsd(ndir, ldvs, n)
  DOUBLE PRECISION :: work(lwork), workd(ndir, lwork)
  INTEGER :: iwork(*)
  LOGICAL :: bwork(*)
  LOGICAL, EXTERNAL :: select

  DOUBLE PRECISION, PARAMETER :: EIG_TOL = 1.0D-8
  DOUBLE PRECISION, PARAMETER :: DEF_TOL = 1.0D-10
  COMPLEX*16, PARAMETER :: CZERO = (0.0D0, 0.0D0)
  COMPLEX*16, PARAMETER :: CONE = (1.0D0, 0.0D0)

  INTEGER :: i, j, k, idir, m_eig, info2
  LOGICAL :: LSAME, use_vs
  COMPLEX*16 :: uv, alpha_i
  DOUBLE PRECISION :: trsyl_scale

  DOUBLE PRECISION, ALLOCATABLE :: T(:,:), VS_local(:,:)
  DOUBLE PRECISION, ALLOCATABLE :: VL_real(:,:), VR_real(:,:)
  DOUBLE PRECISION, ALLOCATABLE :: G_bar_real(:,:), P_bar(:,:), temp_r(:,:), ad_2d(:,:)
  DOUBLE PRECISION, ALLOCATABLE :: vsd_2d(:,:), eig_work(:)
  COMPLEX*16, ALLOCATABLE :: VL_c(:,:), VR_c(:,:), VL_tmp(:,:)
  COMPLEX*16, ALLOCATABLE :: G_bar_c(:,:), d_vec(:), wdc(:)

  EXTERNAL :: DGEESX, LSAME, DGEMM, DTREVC, DTRSYL, ZGEMM

  info = 0
  use_vs = LSAME(jobvs, 'V')

  IF (n <= 0) THEN
    sdim = 0
    RETURN
  END IF

  ALLOCATE(T(n,n), VS_local(n,n), VL_real(n,n), VR_real(n,n))
  ALLOCATE(G_bar_real(n,n), P_bar(n,n), temp_r(n,n), ad_2d(n,n))
  ALLOCATE(vsd_2d(n,n), eig_work(3*n))
  ALLOCATE(VL_c(n,n), VR_c(n,n), VL_tmp(n,n))
  ALLOCATE(G_bar_c(n,n), d_vec(n), wdc(n))

  DO j = 1, n
    DO i = 1, n
      T(i,j) = a(i,j)
    END DO
  END DO

  CALL DGEESX('V', sort, select, sense, n, T, n, sdim, wr, wi, VS_local, n, &
                rconde, rcondv, work, lwork, iwork, liwork, bwork, info)
  IF (info /= 0) THEN
    DEALLOCATE(T, VS_local, VL_real, VR_real, G_bar_real, P_bar, temp_r, ad_2d, &
               vsd_2d, eig_work, VL_c, VR_c, VL_tmp, G_bar_c, d_vec, wdc)
    RETURN
  END IF

  IF (use_vs) THEN
    DO j = 1, n
      DO i = 1, n
        vs(i,j) = VS_local(i,j)
      END DO
    END DO
  END IF

  CALL DTREVC('B', 'A', bwork, n, T, n, VL_real, n, VR_real, n, n, m_eig, eig_work, info2)

  k = 1
  DO WHILE (k <= n)
    IF (k < n .AND. ABS(wi(k)) > EIG_TOL) THEN
      DO i = 1, n
        VR_c(i,k) = DCMPLX(VR_real(i,k), VR_real(i,k+1))
        VR_c(i,k+1) = DCMPLX(VR_real(i,k), -VR_real(i,k+1))
        VL_c(i,k) = DCMPLX(VL_real(i,k), VL_real(i,k+1))
        VL_c(i,k+1) = DCMPLX(VL_real(i,k), -VL_real(i,k+1))
      END DO
      k = k + 2
    ELSE
      DO i = 1, n
        VR_c(i,k) = DCMPLX(VR_real(i,k), 0.0D0)
        VL_c(i,k) = DCMPLX(VL_real(i,k), 0.0D0)
      END DO
      k = k + 1
    END IF
  END DO

  DO k = 1, n
    uv = CZERO
    DO i = 1, n
      uv = uv + DCONJG(VL_c(i,k)) * VR_c(i,k)
    END DO
    d_vec(k) = uv
    IF (ABS(uv) < DEF_TOL) THEN
      info = -100
      DEALLOCATE(T, VS_local, VL_real, VR_real, G_bar_real, P_bar, temp_r, ad_2d, &
                 vsd_2d, eig_work, VL_c, VR_c, VL_tmp, G_bar_c, d_vec, wdc)
      RETURN
    END IF
  END DO

  DO i = 1, n
    DO j = i+1, n
      IF (ABS(DCMPLX(wr(i)-wr(j), wi(i)-wi(j))) < EIG_TOL) THEN
        IF (.NOT. (ABS(wi(i) + wi(j)) < EIG_TOL .AND. ABS(wr(i) - wr(j)) < EIG_TOL)) THEN
          info = -200
          DEALLOCATE(T, VS_local, VL_real, VR_real, G_bar_real, P_bar, temp_r, ad_2d, &
                     vsd_2d, eig_work, VL_c, VR_c, VL_tmp, G_bar_c, d_vec, wdc)
          RETURN
        END IF
      END IF
    END DO
  END DO

  DO idir = 1, ndir
    DO j = 1, n
      wdc(j) = DCMPLX(wrd(idir, j), wid(idir, j))
    END DO

    DO j = 1, n
      DO i = 1, n
        VL_tmp(i,j) = VL_c(i,j)
      END DO
    END DO
    DO i = 1, n
      alpha_i = wdc(i) / DCONJG(d_vec(i))
      DO k = 1, n
        VL_tmp(k,i) = alpha_i * VL_tmp(k,i)
      END DO
    END DO
    CALL ZGEMM('N', 'C', n, n, n, CONE, VL_tmp, n, VR_c, n, CZERO, G_bar_c, n)

    DO j = 1, n
      DO i = 1, n
        G_bar_real(i,j) = DBLE(G_bar_c(i,j))
      END DO
    END DO

    IF (use_vs) THEN
      DO j = 1, n
        DO i = 1, n
          vsd_2d(i,j) = vsd(idir, i, j)
        END DO
      END DO

      CALL DGEMM('T', 'N', n, n, n, 1.0D0, VS_local, n, vsd_2d, n, 0.0D0, P_bar, n)

      DO j = 1, n
        DO i = 1, j
          temp_r(i,j) = 0.0D0
        END DO
        DO i = j+1, n
          temp_r(i,j) = P_bar(i,j) - P_bar(j,i)
        END DO
      END DO

      CALL DTRSYL('T', 'T', -1, n, n, T, n, T, n, temp_r, n, trsyl_scale, info2)

      DO j = 1, n
        DO i = j+1, n
          G_bar_real(i,j) = G_bar_real(i,j) - temp_r(i,j) / trsyl_scale
        END DO
      END DO
    END IF

    CALL DGEMM('N', 'N', n, n, n, 1.0D0, VS_local, n, G_bar_real, n, 0.0D0, temp_r, n)
    CALL DGEMM('N', 'T', n, n, n, 1.0D0, temp_r, n, VS_local, n, 0.0D0, ad_2d, n)

    DO j = 1, n
      DO i = 1, n
        ad(idir, i, j) = ad_2d(i, j)
      END DO
    END DO
  END DO

  DEALLOCATE(T, VS_local, VL_real, VR_real, G_bar_real, P_bar, temp_r, ad_2d, &
             vsd_2d, eig_work, VL_c, VR_c, VL_tmp, G_bar_c, d_vec, wdc)
END SUBROUTINE DGEESX_BV
