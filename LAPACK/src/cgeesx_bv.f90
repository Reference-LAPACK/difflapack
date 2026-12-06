SUBROUTINE CGEESX_BV(jobvs, sort, select, sense, n, a, ad, lda, sdim, w, wd, vs, vsd, ldvs, rconde, rcondv, &
    work, workd, lwork, rwork, rworkd, bwork, info, ndir)
  IMPLICIT NONE
  CHARACTER, INTENT(IN) :: jobvs, sort, sense
  INTEGER, INTENT(IN) :: n, lda, ldvs, lwork, ndir
  INTEGER, INTENT(OUT) :: sdim, info
  REAL, INTENT(OUT) :: rconde, rcondv
  COMPLEX, INTENT(IN) :: a(lda, *)
  COMPLEX, INTENT(OUT) :: ad(ndir, n, lda), w(*), vs(ldvs, *)
  COMPLEX, INTENT(IN) :: wd(ndir, n), vsd(ndir, ldvs, n)
  COMPLEX :: work(lwork), workd(ndir, lwork)
  REAL :: rwork(n), rworkd(ndir, n)
  LOGICAL :: bwork(*)
  LOGICAL, EXTERNAL :: select

  COMPLEX, PARAMETER :: CZERO = (0.0E0, 0.0E0)
  COMPLEX, PARAMETER :: CONE = (1.0E0, 0.0E0)
  REAL, PARAMETER :: EIG_TOL = 1.0E-4

  COMPLEX, ALLOCATABLE :: T(:,:), VS_local(:,:), VL(:,:), VR(:,:)
  COMPLEX, ALLOCATABLE :: VL_tmp(:,:), G_bar(:,:), temp(:,:), ad_2d(:,:), P_bar(:,:)
  COMPLEX, ALLOCATABLE :: eig_work(:), wd_2d(:), vsd_2d(:,:), d_vec(:)
  REAL, ALLOCATABLE :: rwork_trevc(:)
  COMPLEX :: alpha_i
  REAL :: trsyl_scale, diff_mag
  INTEGER :: i, j, k, m_eig, info2, idir
  LOGICAL :: LSAME, use_vs
  EXTERNAL :: CGEESX, LSAME, CGEMM, CTREVC, CTRSYL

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

  CALL CGEESX('V', sort, select, sense, n, T, n, sdim, w, VS_local, n, &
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

  CALL CTREVC('B', 'A', bwork, n, T, n, VL, n, VR, n, n, m_eig, eig_work, rwork_trevc, info2)

  DO i = 1, n
    d_vec(i) = CZERO
    DO k = 1, n
      d_vec(i) = d_vec(i) + CONJG(VL(k,i)) * VR(k,i)
    END DO
  END DO

  DO idir = 1, ndir
    DO j = 1, n
      wd_2d(j) = wd(idir, j)
    END DO

    DO j = 1, n
      alpha_i = wd_2d(j) / CONJG(d_vec(j))
      DO i = 1, n
        VL_tmp(i,j) = alpha_i * VL(i,j)
      END DO
    END DO
    CALL CGEMM('N', 'C', n, n, n, CONE, VL_tmp, n, VR, n, CZERO, G_bar, n)

    IF (use_vs) THEN
      DO j = 1, n
        DO i = 1, n
          vsd_2d(i,j) = vsd(idir, i, j)
        END DO
      END DO

      CALL CGEMM('C', 'N', n, n, n, CONE, VS_local, n, vsd_2d, n, CZERO, P_bar, n)

      DO j = 1, n
        DO i = 1, j
          temp(i,j) = CZERO
        END DO
        DO i = j+1, n
          temp(i,j) = P_bar(i,j) - CONJG(P_bar(j,i))
        END DO
      END DO

      CALL CTRSYL('C', 'C', -1, n, n, T, n, T, n, temp, n, trsyl_scale, info2)

      DO j = 1, n
        DO i = j+1, n
          G_bar(i,j) = G_bar(i,j) - temp(i,j) / trsyl_scale
        END DO
      END DO
    END IF

    CALL CGEMM('N', 'N', n, n, n, CONE, VS_local, n, G_bar, n, CZERO, temp, n)
    CALL CGEMM('N', 'C', n, n, n, CONE, temp, n, VS_local, n, CZERO, ad_2d, n)

    DO j = 1, n
      DO i = 1, n
        ad(idir, i, j) = ad_2d(i, j)
      END DO
    END DO
  END DO

  DEALLOCATE(T, VS_local, VL, VR, VL_tmp, G_bar, temp, ad_2d, P_bar, eig_work, wd_2d, vsd_2d, d_vec)
END SUBROUTINE CGEESX_BV
