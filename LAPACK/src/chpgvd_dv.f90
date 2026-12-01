!  CHPGVD_DV: vector forward mode — one primal CHPGV, then CGEMM per direction (Hermitian packed).
!
!  =====================================================================
SUBROUTINE CHPGVD_DV(itype, jobz, uplo, n, ap, apd, bp, bpd, w, wd, z, zd, ldz,  work, workd, info, ndir)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: itype, ldz, n, ndir
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info
  COMPLEX, INTENT(INOUT) :: ap(*), bp(*)
  COMPLEX, INTENT(IN) :: apd(ndir, n*(n+1)/2), bpd(ndir, n*(n+1)/2)
  REAL, INTENT(OUT) :: w(n), wd(ndir, n)
  COMPLEX, INTENT(OUT) :: z(ldz, n), zd(ndir, ldz, n)
  COMPLEX :: work(*), workd(*)

  INTEGER :: idir, i, j, k, npack, kk, irow, lw, lrw
  COMPLEX :: v_dA_v, v_dB_v, numer
  REAL :: lambda_i, denom
  LOGICAL :: compute_z
  LOGICAL, EXTERNAL :: LSAME
  EXTERNAL :: CHPGVD, CGEMM, CLACPY

  COMPLEX, PARAMETER :: CZERO = (0.0E0, 0.0E0), CONE = (1.0E0, 0.0E0)
  REAL, PARAMETER :: DZERO = 0.0E0
  REAL, PARAMETER :: EIG_TOL = 1.0E-4, DEF_TOL = 1.0E-5

  COMPLEX, ALLOCATABLE :: ap_local(:), bp_local(:)
  COMPLEX, ALLOCATABLE :: B_orig(:, :), ad_full(:, :), bd_full(:, :)
  COMPLEX, ALLOCATABLE :: v(:, :), dA_v(:, :), dB_v(:, :), B_v(:, :)
  COMPLEX, ALLOCATABLE :: Fmat(:, :)
  REAL, ALLOCATABLE :: vBv_vec(:)
  COMPLEX, ALLOCATABLE :: work_loc(:)
  REAL, ALLOCATABLE :: rwork_loc(:)
  INTEGER, ALLOCATABLE :: iwork_loc(:)
  INTEGER :: liw

  compute_z = LSAME(jobz, 'V')
  wd = DZERO
  IF (compute_z) zd = CZERO
  npack = n*(n + 1)/2

  ALLOCATE(ap_local(npack), bp_local(npack))
  DO i = 1, npack
    ap_local(i) = ap(i)
    bp_local(i) = bp(i)
  END DO

  ALLOCATE(B_orig(n, n))
  kk = 1
  IF (LSAME(uplo, 'U')) THEN
    DO j = 1, n
      DO irow = 1, j
        B_orig(irow, j) = bp_local(kk)
        B_orig(j, irow) = CONJG(B_orig(irow, j))
        kk = kk + 1
      END DO
    END DO
  ELSE
    DO j = 1, n
      DO irow = j, n
        B_orig(irow, j) = bp_local(kk)
        B_orig(j, irow) = CONJG(B_orig(irow, j))
        kk = kk + 1
      END DO
    END DO
  END IF

  lw = MAX(2*n*n + 10*n, 2*n, 1)
  lrw = MAX(1 + 5*n + 2*n*n + 10*n, 3*n - 2, 1)
  liw = MAX(3 + 5*n, 1)
  ALLOCATE(work_loc(lw), rwork_loc(lrw), iwork_loc(liw))
  CALL CHPGVD(itype, jobz, uplo, n, ap_local, bp_local, w, z, ldz, &
              work_loc, lw, rwork_loc, lrw, iwork_loc, liw, info)
  DEALLOCATE(work_loc, rwork_loc, iwork_loc)

  DO i = 1, npack
    ap(i) = ap_local(i)
    bp(i) = bp_local(i)
  END DO
  DEALLOCATE(ap_local, bp_local)

  IF (info /= 0) THEN
    DEALLOCATE(B_orig)
    RETURN
  END IF

  IF (.NOT. compute_z) THEN
    DEALLOCATE(B_orig)
    RETURN
  END IF

  ALLOCATE(v(n, n))
  CALL CLACPY('A', n, n, z, ldz, v, n)

  DO i = 1, n
    DO j = i + 1, n
      IF (ABS(w(i) - w(j)) < EIG_TOL) THEN
        info = -301
        DEALLOCATE(B_orig, v)
        RETURN
      END IF
    END DO
  END DO

  ALLOCATE(ad_full(n, n), bd_full(n, n), dA_v(n, n), dB_v(n, n), B_v(n, n), vBv_vec(n), Fmat(n, n))
  CALL CGEMM('N', 'N', n, n, n, CONE, B_orig, n, v, n, CZERO, B_v, n)

  DO i = 1, n
    vBv_vec(i) = DZERO
    DO k = 1, n
      vBv_vec(i) = vBv_vec(i) + REAL(CONJG(v(k, i))*B_v(k, i))
    END DO
    IF (ABS(vBv_vec(i)) < DEF_TOL) THEN
      info = -300
      DEALLOCATE(B_orig, v, ad_full, bd_full, dA_v, dB_v, B_v, vBv_vec, Fmat)
      RETURN
    END IF
  END DO

  Fmat = CZERO
  DO i = 1, n
    DO j = 1, n
      IF (i /= j) THEN
        IF (ABS(w(j) - w(i)) > 1.0E0*EPSILON(1.0E0)*MAX(ABS(w(i)), ABS(w(j)), 1.0E0)) THEN
          Fmat(i, j) = CONE/CMPLX(w(i) - w(j), 0.0E0)
        END IF
      END IF
    END DO
  END DO

  DO idir = 1, ndir
    kk = 1
    IF (LSAME(uplo, 'U')) THEN
      DO j = 1, n
        DO irow = 1, j
          ad_full(irow, j) = apd(idir, kk)
          ad_full(j, irow) = CONJG(ad_full(irow, j))
          bd_full(irow, j) = bpd(idir, kk)
          bd_full(j, irow) = CONJG(bd_full(irow, j))
          kk = kk + 1
        END DO
      END DO
    ELSE
      DO j = 1, n
        DO irow = j, n
          ad_full(irow, j) = apd(idir, kk)
          ad_full(j, irow) = CONJG(ad_full(irow, j))
          bd_full(irow, j) = bpd(idir, kk)
          bd_full(j, irow) = CONJG(bd_full(irow, j))
          kk = kk + 1
        END DO
      END DO
    END IF

    CALL CGEMM('N', 'N', n, n, n, CONE, ad_full, n, v, n, CZERO, dA_v, n)
    CALL CGEMM('N', 'N', n, n, n, CONE, bd_full, n, v, n, CZERO, dB_v, n)

    DO i = 1, n
      v_dA_v = CZERO
      v_dB_v = CZERO
      DO k = 1, n
        v_dA_v = v_dA_v + CONJG(v(k, i))*dA_v(k, i)
        v_dB_v = v_dB_v + CONJG(v(k, i))*dB_v(k, i)
      END DO
      lambda_i = w(i)
      numer = v_dA_v - CMPLX(lambda_i, 0.0E0)*v_dB_v
      wd(idir, i) = REAL(numer)/vBv_vec(i)
    END DO

    zd(idir, 1:n, 1:n) = CZERO
    DO i = 1, n
      lambda_i = w(i)
      DO j = 1, n
        IF (i /= j) THEN
          numer = CZERO
          DO k = 1, n
            numer = numer + CONJG(v(k, j))*(dA_v(k, i) - CMPLX(lambda_i, 0.0E0)*dB_v(k, i))
          END DO
          denom = vBv_vec(j)
          IF (ABS(denom) > DEF_TOL) THEN
            numer = numer/denom
            DO k = 1, n
              zd(idir, k, i) = zd(idir, k, i) + Fmat(i, j)*numer*v(k, j)
            END DO
          END IF
        END IF
      END DO
    END DO

    DO i = 1, n
      v_dB_v = CZERO
      DO k = 1, n
        v_dB_v = v_dB_v + CONJG(v(k, i))*dB_v(k, i)
      END DO
      numer = -v_dB_v / CMPLX(2.0E0, 0.0E0)
      DO k = 1, n
        zd(idir, k, i) = zd(idir, k, i) + numer*v(k, i)
      END DO
    END DO
  END DO

  DEALLOCATE(B_orig, v, ad_full, bd_full, dA_v, dB_v, B_v, vBv_vec, Fmat)

END SUBROUTINE CHPGVD_DV
