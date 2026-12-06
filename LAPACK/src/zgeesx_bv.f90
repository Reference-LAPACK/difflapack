SUBROUTINE ZGEESX_BV(jobvs, sort, select, sense, n, a, ad, lda, sdim, w, wd, vs, vsd, ldvs, rconde, rcondv, &
    work, workd, lwork, rwork, rworkd, bwork, info, ndir)
  IMPLICIT NONE
  CHARACTER, INTENT(IN) :: jobvs, sort, sense
  INTEGER, INTENT(IN) :: n, lda, ldvs, lwork, ndir
  INTEGER, INTENT(OUT) :: sdim, info
  DOUBLE PRECISION, INTENT(OUT) :: rconde, rcondv
  COMPLEX*16, INTENT(IN) :: a(lda, *)
  COMPLEX*16, INTENT(OUT) :: ad(ndir, lda, n), w(*), vs(ldvs, *)
  COMPLEX*16, INTENT(IN) :: wd(ndir, n), vsd(ndir, ldvs, n)
  COMPLEX*16 :: work(lwork), workd(ndir, lwork)
  DOUBLE PRECISION :: rwork(n), rworkd(ndir, n)
  LOGICAL :: bwork(*)
  LOGICAL, EXTERNAL :: select

  COMPLEX*16, PARAMETER :: CZERO = (0.0D0, 0.0D0)
  COMPLEX*16, PARAMETER :: CONE = (1.0D0, 0.0D0)
  DOUBLE PRECISION, PARAMETER :: EIG_TOL = 1.0D-8

  COMPLEX*16, ALLOCATABLE :: T(:,:), VS_local(:,:), VL(:,:), VR(:,:)
  COMPLEX*16, ALLOCATABLE :: VL_tmp(:,:), G_bar(:,:), temp(:,:), ad_2d(:,:), P_bar(:,:)
  COMPLEX*16, ALLOCATABLE :: eig_work(:), wd_2d(:), vsd_2d(:,:), d_vec(:)
  DOUBLE PRECISION, ALLOCATABLE :: rwork_trevc(:)
  COMPLEX*16 :: alpha_i
  DOUBLE PRECISION :: trsyl_scale, diff_mag
  INTEGER :: i, j, k, m_eig, info2, idir
  LOGICAL :: LSAME, use_vs
  EXTERNAL :: ZGEESX, LSAME, ZGEMM, ZTREVC, ZTRSYL

  info = 0
  use_vs = LSAME(jobvs, 'V')

  IF (n <= 0) THEN
    sdim = 0
    RETURN
  END IF

  ALLOCATE(T(n,n), VS_local(n,n), VL(n,n), VR(n,n))
  ALLOCATE(VL_tmp(n,n), G_bar(n,n), temp(n,n), ad_2d(n,n), P_bar(n,n))
  ALLOCATE(eig_work(2*n), wd_2d(n), vsd_2d(n,n), d_vec(n), rwork_trevc(n))

  DO j = 1, n
    DO i = 1, n
      T(i,j) = a(i,j)
    END DO
  END DO

  CALL ZGEESX('V', sort, select, sense, n, T, n, sdim, w, VS_local, n, &
               rconde, rcondv, work, lwork, rwork, bwork, info)
  IF (info /= 0) THEN
    DEALLOCATE(T, VS_local, VL, VR, VL_tmp, G_bar, temp, ad_2d, P_bar, eig_work, wd_2d, vsd_2d, d_vec, rwork_trevc)
    RETURN
  END IF

  IF (use_vs) THEN
    DO j = 1, n
      DO i = 1, n
        vs(i,j) = VS_local(i,j)
      END DO
    END DO
  END IF

  DO i = 1, n-1
    DO j = i+1, n
      diff_mag = ABS(w(i) - w(j))
      IF (diff_mag < EIG_TOL) THEN
        info = -200
        DEALLOCATE(T, VS_local, VL, VR, VL_tmp, G_bar, temp, ad_2d, P_bar, eig_work, wd_2d, vsd_2d, d_vec, rwork_trevc)
        RETURN
      END IF
    END DO
  END DO

  CALL ZTREVC('B', 'A', bwork, n, T, n, VL, n, VR, n, n, m_eig, eig_work, rwork_trevc, info2)

  DO i = 1, n
    d_vec(i) = CZERO
    DO k = 1, n
      d_vec(i) = d_vec(i) + DCONJG(VL(k,i)) * VR(k,i)
    END DO
  END DO

  DO idir = 1, ndir
    DO j = 1, n
      wd_2d(j) = wd(idir, j)
    END DO

    DO j = 1, n
      alpha_i = wd_2d(j) / DCONJG(d_vec(j))
      DO i = 1, n
        VL_tmp(i,j) = alpha_i * VL(i,j)
      END DO
    END DO
    CALL ZGEMM('N', 'C', n, n, n, CONE, VL_tmp, n, VR, n, CZERO, G_bar, n)

    IF (use_vs) THEN
      DO j = 1, n
        DO i = 1, n
          vsd_2d(i,j) = vsd(idir, i, j)
        END DO
      END DO

      CALL ZGEMM('C', 'N', n, n, n, CONE, VS_local, n, vsd_2d, n, CZERO, P_bar, n)

      DO j = 1, n
        DO i = 1, j
          temp(i,j) = CZERO
        END DO
        DO i = j+1, n
          temp(i,j) = P_bar(i,j) - DCONJG(P_bar(j,i))
        END DO
      END DO

      CALL ZTRSYL('C', 'C', -1, n, n, T, n, T, n, temp, n, trsyl_scale, info2)

      DO j = 1, n
        DO i = j+1, n
          G_bar(i,j) = G_bar(i,j) - temp(i,j) / trsyl_scale
        END DO
      END DO
    END IF

    CALL ZGEMM('N', 'N', n, n, n, CONE, VS_local, n, G_bar, n, CZERO, temp, n)
    CALL ZGEMM('N', 'C', n, n, n, CONE, temp, n, VS_local, n, CZERO, ad_2d, n)

    DO j = 1, n
      DO i = 1, n
        ad(idir, i, j) = ad_2d(i, j)
      END DO
    END DO
  END DO

  DEALLOCATE(T, VS_local, VL, VR, VL_tmp, G_bar, temp, ad_2d, P_bar, eig_work, wd_2d, vsd_2d, d_vec)
END SUBROUTINE ZGEESX_BV
