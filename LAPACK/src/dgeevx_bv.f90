SUBROUTINE DGEEVX_BV(balanc, jobvl, jobvr, sense, n, a, ad, lda, wr, wrd, wi, wid, vl, vld, ldvl, vr, vrd, ldvr, &
    ilo, ihi, scale, abnrm, rconde, rcondv, work, workd, lwork, iwork, info, ndir)
  IMPLICIT NONE
  CHARACTER, INTENT(IN) :: balanc, jobvl, jobvr, sense
  INTEGER, INTENT(IN) :: n, lda, ldvl, ldvr, lwork, ndir
  INTEGER, INTENT(OUT) :: ilo, ihi, info
  INTEGER, INTENT(INOUT) :: iwork(*)
  DOUBLE PRECISION, INTENT(IN) :: a(lda, *)
  DOUBLE PRECISION, INTENT(OUT) :: ad(ndir, n, lda), wr(*), wi(*), vl(ldvl, *), vr(ldvr, *), scale(*), abnrm, rconde(*), rcondv(*)
  DOUBLE PRECISION, INTENT(IN) :: wrd(ndir, n), wid(ndir, n), vld(ndir, ldvl, n), vrd(ndir, ldvr, n)
  DOUBLE PRECISION :: work(lwork), workd(ndir, lwork)

  DOUBLE PRECISION, PARAMETER :: EIG_TOL = 1.0D-8
  DOUBLE PRECISION, PARAMETER :: DEF_TOL = 1.0D-10
  COMPLEX*16, PARAMETER :: CZERO = (0.0D0, 0.0D0)
  COMPLEX*16, PARAMETER :: CONE = (1.0D0, 0.0D0)

  INTEGER :: i, j, k, idir
  LOGICAL :: LSAME, use_vl, use_vr
  COMPLEX*16 :: uv

  DOUBLE PRECISION, ALLOCATABLE :: ac(:,:), vl_int(:,:), vr_int(:,:)
  COMPLEX*16, ALLOCATABLE :: wc(:), wdc(:), vl_c(:,:), vr_c(:,:)
  COMPLEX*16, ALLOCATABLE :: vld_c(:,:), vrd_c(:,:), s_vec(:)
  COMPLEX*16, ALLOCATABLE :: G_bar(:,:), temp(:,:), ad_c(:,:)
  COMPLEX*16, ALLOCATABLE :: R_mat(:,:), L_mat(:,:)

  EXTERNAL :: DGEEVX, LSAME, ZGEMM

  info = 0
  use_vl = LSAME(jobvl, 'V')
  use_vr = LSAME(jobvr, 'V')

  ALLOCATE(ac(n,n), vl_int(n,n), vr_int(n,n))
  ALLOCATE(wc(n), wdc(n), vl_c(n,n), vr_c(n,n))
  ALLOCATE(vld_c(n,n), vrd_c(n,n), s_vec(n))
  ALLOCATE(G_bar(n,n), temp(n,n), ad_c(n,n))
  ALLOCATE(R_mat(n,n), L_mat(n,n))

  DO j = 1, n
    DO i = 1, n
      ac(i,j) = a(i,j)
    END DO
  END DO

  CALL DGEEVX(balanc, 'V', 'V', sense, n, ac, n, wr, wi, vl_int, n, vr_int, n, &
               ilo, ihi, scale, abnrm, rconde, rcondv, work, lwork, iwork, info)
  IF (info /= 0) THEN
    DEALLOCATE(ac, vl_int, vr_int, wc, wdc, vl_c, vr_c, vld_c, vrd_c, &
               s_vec, G_bar, temp, ad_c, R_mat, L_mat)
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

  k = 1
  DO WHILE (k <= n)
    IF (k < n .AND. ABS(wi(k)) > EIG_TOL) THEN
      wc(k) = DCMPLX(wr(k), wi(k))
      wc(k+1) = DCMPLX(wr(k+1), wi(k+1))
      DO i = 1, n
        vr_c(i,k) = DCMPLX(vr_int(i,k), vr_int(i,k+1))
        vr_c(i,k+1) = DCMPLX(vr_int(i,k), -vr_int(i,k+1))
        vl_c(i,k) = DCMPLX(vl_int(i,k), vl_int(i,k+1))
        vl_c(i,k+1) = DCMPLX(vl_int(i,k), -vl_int(i,k+1))
      END DO
      k = k + 2
    ELSE
      wc(k) = DCMPLX(wr(k), 0.0D0)
      DO i = 1, n
        vr_c(i,k) = DCMPLX(vr_int(i,k), 0.0D0)
        vl_c(i,k) = DCMPLX(vl_int(i,k), 0.0D0)
      END DO
      k = k + 1
    END IF
  END DO

  DO k = 1, n
    uv = CZERO
    DO i = 1, n
      uv = uv + DCONJG(vl_c(i,k)) * vr_c(i,k)
    END DO
    s_vec(k) = uv
    IF (ABS(uv) < DEF_TOL) THEN
      info = -100
      DEALLOCATE(ac, vl_int, vr_int, wc, wdc, vl_c, vr_c, vld_c, vrd_c, &
                 s_vec, G_bar, temp, ad_c, R_mat, L_mat)
      RETURN
    END IF
  END DO

  DO i = 1, n
    DO j = i+1, n
      IF (ABS(wc(i) - wc(j)) < EIG_TOL) THEN
        IF (.NOT. (ABS(wi(i) + wi(j)) < EIG_TOL .AND. ABS(wr(i) - wr(j)) < EIG_TOL)) THEN
          info = -101
          DEALLOCATE(ac, vl_int, vr_int, wc, wdc, vl_c, vr_c, vld_c, vrd_c, &
                     s_vec, G_bar, temp, ad_c, R_mat, L_mat)
          RETURN
        END IF
      END IF
    END DO
  END DO

  DO idir = 1, ndir
    DO j = 1, n
      wdc(j) = DCMPLX(wrd(idir,j), wid(idir,j))
    END DO

    IF (use_vr) THEN
      k = 1
      DO WHILE (k <= n)
        IF (k < n .AND. ABS(wi(k)) > EIG_TOL) THEN
          DO i = 1, n
            vrd_c(i,k) = DCMPLX(vrd(idir,i,k), vrd(idir,i,k+1))
            vrd_c(i,k+1) = DCMPLX(vrd(idir,i,k), -vrd(idir,i,k+1))
          END DO
          k = k + 2
        ELSE
          DO i = 1, n
            vrd_c(i,k) = DCMPLX(vrd(idir,i,k), 0.0D0)
          END DO
          k = k + 1
        END IF
      END DO
      CALL ZGEMM('C', 'N', n, n, n, CONE, vr_c, n, vrd_c, n, CZERO, R_mat, n)
    ELSE
      DO j = 1, n
        DO i = 1, n
          R_mat(i,j) = CZERO
        END DO
      END DO
    END IF

    IF (use_vl) THEN
      k = 1
      DO WHILE (k <= n)
        IF (k < n .AND. ABS(wi(k)) > EIG_TOL) THEN
          DO i = 1, n
            vld_c(i,k) = DCMPLX(vld(idir,i,k), vld(idir,i,k+1))
            vld_c(i,k+1) = DCMPLX(vld(idir,i,k), -vld(idir,i,k+1))
          END DO
          k = k + 2
        ELSE
          DO i = 1, n
            vld_c(i,k) = DCMPLX(vld(idir,i,k), 0.0D0)
          END DO
          k = k + 1
        END IF
      END DO
      CALL ZGEMM('C', 'N', n, n, n, CONE, vl_c, n, vld_c, n, CZERO, L_mat, n)
    ELSE
      DO j = 1, n
        DO i = 1, n
          L_mat(i,j) = CZERO
        END DO
      END DO
    END IF

    DO i = 1, n
      G_bar(i,i) = wdc(i) / DCONJG(s_vec(i))
      DO j = 1, n
        IF (j /= i) THEN
          G_bar(j,i) = (R_mat(j,i) / DCONJG(s_vec(j)) &
                       - DCONJG(L_mat(i,j)) / DCONJG(s_vec(i))) &
                       / DCONJG(wc(i) - wc(j))
        END IF
      END DO
    END DO

    CALL ZGEMM('N', 'N', n, n, n, CONE, vl_c, n, G_bar, n, CZERO, temp, n)
    CALL ZGEMM('N', 'C', n, n, n, CONE, temp, n, vr_c, n, CZERO, ad_c, n)

    DO j = 1, n
      DO i = 1, n
        ad(idir, i, j) = DBLE(ad_c(i,j))
      END DO
    END DO
  END DO

  DEALLOCATE(ac, vl_int, vr_int, wc, wdc, vl_c, vr_c, vld_c, vrd_c, &
             s_vec, G_bar, temp, ad_c, R_mat, L_mat)
END SUBROUTINE DGEEVX_BV
