SUBROUTINE ZGEEVX_BV(balanc, jobvl, jobvr, sense, n, a, ad, lda, w, wd, vl, vld, ldvl, vr, vrd, ldvr, &
    ilo, ihi, scale, abnrm, rconde, rcondv, work, workd, lwork, rwork, rworkd, info, ndir)
  IMPLICIT NONE
  CHARACTER, INTENT(IN) :: balanc, jobvl, jobvr, sense
  INTEGER, INTENT(IN) :: n, lda, ldvl, ldvr, lwork, ndir
  INTEGER, INTENT(OUT) :: ilo, ihi, info
  COMPLEX*16, INTENT(IN) :: a(lda, *)
  COMPLEX*16, INTENT(OUT) :: ad(ndir, lda, n), w(*), vl(ldvl, *), vr(ldvr, *)
  COMPLEX*16, INTENT(IN) :: wd(ndir, n), vld(ndir, ldvl, n), vrd(ndir, ldvr, n)
  DOUBLE PRECISION, INTENT(OUT) :: scale(*), abnrm, rconde(*), rcondv(*)
  COMPLEX*16 :: work(lwork), workd(ndir, lwork)
  DOUBLE PRECISION :: rwork(2*n), rworkd(ndir, 2*n)

  COMPLEX*16, PARAMETER :: CZERO = (0.0D0, 0.0D0)
  COMPLEX*16, PARAMETER :: CONE = (1.0D0, 0.0D0)
  DOUBLE PRECISION, PARAMETER :: EIG_TOL = 1.0D-8
  DOUBLE PRECISION, PARAMETER :: DEF_TOL = 1.0D-10

  INTEGER :: i, j, k, idir
  LOGICAL :: LSAME, use_vl, use_vr
  COMPLEX*16 :: uv

  COMPLEX*16, ALLOCATABLE :: ac(:,:), vl_int(:,:), vr_int(:,:), s_vec(:)
  COMPLEX*16, ALLOCATABLE :: G_bar(:,:), temp(:,:), ad_2d(:,:)
  COMPLEX*16, ALLOCATABLE :: R_mat(:,:), L_mat(:,:)
  COMPLEX*16, ALLOCATABLE :: wd_2d(:), vrd_2d(:,:), vld_2d(:,:)

  EXTERNAL :: ZGEEVX, LSAME, ZGEMM

  info = 0
  use_vl = LSAME(jobvl, 'V')
  use_vr = LSAME(jobvr, 'V')

  ALLOCATE(ac(n,n), vl_int(n,n), vr_int(n,n), s_vec(n))
  ALLOCATE(G_bar(n,n), temp(n,n), ad_2d(n,n))
  ALLOCATE(R_mat(n,n), L_mat(n,n))
  ALLOCATE(wd_2d(n), vrd_2d(n,n), vld_2d(n,n))

  DO j = 1, n
    DO i = 1, n
      ac(i,j) = a(i,j)
    END DO
  END DO

  CALL ZGEEVX(balanc, 'V', 'V', sense, n, ac, n, w, vl_int, n, vr_int, n, &
               ilo, ihi, scale, abnrm, rconde, rcondv, work, lwork, rwork, info)
  IF (info /= 0) THEN
    DEALLOCATE(ac, vl_int, vr_int, s_vec, G_bar, temp, ad_2d, R_mat, L_mat, wd_2d, vrd_2d, vld_2d)
    RETURN
  END IF

  IF (use_vl) THEN
    DO j = 1, n
      DO i = 1, n
        vl(i,j) = vl_int(i,j)
      END DO
    END DO
  END IF
  IF (use_vr) THEN
    DO j = 1, n
      DO i = 1, n
        vr(i,j) = vr_int(i,j)
      END DO
    END DO
  END IF

  DO k = 1, n
    uv = CZERO
    DO i = 1, n
      uv = uv + DCONJG(vl_int(i,k)) * vr_int(i,k)
    END DO
    s_vec(k) = uv
    IF (ABS(uv) < DEF_TOL) THEN
      info = -100
      DEALLOCATE(ac, vl_int, vr_int, s_vec, G_bar, temp, ad_2d, R_mat, L_mat, wd_2d, vrd_2d, vld_2d)
      RETURN
    END IF
  END DO

  DO i = 1, n
    DO j = i+1, n
      IF (ABS(w(i) - w(j)) < EIG_TOL) THEN
        info = -101
        DEALLOCATE(ac, vl_int, vr_int, s_vec, G_bar, temp, ad_2d, R_mat, L_mat, wd_2d, vrd_2d, vld_2d)
        RETURN
      END IF
    END DO
  END DO

  DO idir = 1, ndir
    DO j = 1, n
      wd_2d(j) = wd(idir, j)
    END DO
    IF (use_vr) THEN
      DO j = 1, n
        DO i = 1, n
          vrd_2d(i,j) = vrd(idir, i, j)
        END DO
      END DO
      CALL ZGEMM('C', 'N', n, n, n, CONE, vr_int, n, vrd_2d, n, CZERO, R_mat, n)
    ELSE
      DO j = 1, n
        DO i = 1, n
          R_mat(i,j) = CZERO
        END DO
      END DO
    END IF

    IF (use_vl) THEN
      DO j = 1, n
        DO i = 1, n
          vld_2d(i,j) = vld(idir, i, j)
        END DO
      END DO
      CALL ZGEMM('C', 'N', n, n, n, CONE, vl_int, n, vld_2d, n, CZERO, L_mat, n)
    ELSE
      DO j = 1, n
        DO i = 1, n
          L_mat(i,j) = CZERO
        END DO
      END DO
    END IF

    DO i = 1, n
      G_bar(i,i) = wd_2d(i) / DCONJG(s_vec(i))
      DO j = 1, n
        IF (j /= i) THEN
          G_bar(j,i) = (R_mat(j,i) / DCONJG(s_vec(j)) &
                       - DCONJG(L_mat(i,j)) / DCONJG(s_vec(i))) &
                       / DCONJG(w(i) - w(j))
        END IF
      END DO
    END DO

    CALL ZGEMM('N', 'N', n, n, n, CONE, vl_int, n, G_bar, n, CZERO, temp, n)
    CALL ZGEMM('N', 'C', n, n, n, CONE, temp, n, vr_int, n, CZERO, ad_2d, n)

    DO j = 1, n
      DO i = 1, n
        ad(idir, i, j) = ad_2d(i, j)
      END DO
    END DO
  END DO

  DEALLOCATE(ac, vl_int, vr_int, s_vec, G_bar, temp, ad_2d, R_mat, L_mat, wd_2d, vrd_2d, vld_2d)
END SUBROUTINE ZGEEVX_BV
