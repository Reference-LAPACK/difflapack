SUBROUTINE CGEEVX_B(balanc, jobvl, jobvr, sense, n, a, ad, lda, w, wd, vl, vld, ldvl, vr, vrd, ldvr, &
                    ilo, ihi, scale, abnrm, rconde, rcondv, work, workd, lwork, rwork, rworkd, info)
  IMPLICIT NONE
  ! Analytical O(n^3) reverse mode via Giles (2008):
  !   ad = VL * G_bar * VR^H
  CHARACTER, INTENT(IN) :: balanc, jobvl, jobvr, sense
  INTEGER, INTENT(IN) :: n, lda, ldvl, ldvr, lwork
  INTEGER, INTENT(OUT) :: ilo, ihi, info
  COMPLEX, INTENT(INOUT) :: a(lda, *), work(*), workd(*)
  REAL, INTENT(INOUT) :: rwork(*), rworkd(*)
  COMPLEX, INTENT(OUT) :: ad(lda, *), w(*), vl(ldvl, *), vr(ldvr, *)
  COMPLEX, INTENT(IN) :: wd(*), vld(ldvl, *), vrd(ldvr, *)
  REAL, INTENT(OUT) :: scale(*), abnrm, rconde(*), rcondv(*)

  COMPLEX, PARAMETER :: CZERO = (0.0E0, 0.0E0)
  COMPLEX, PARAMETER :: CONE = (1.0E0, 0.0E0)
  REAL, PARAMETER :: EIG_TOL = 1.0E-4
  REAL, PARAMETER :: DEF_TOL = 1.0E-6

  INTEGER :: i, j, k
  LOGICAL :: LSAME, use_vl, use_vr
  COMPLEX :: uv

  COMPLEX, ALLOCATABLE :: ac(:,:), vl_int(:,:), vr_int(:,:)
  COMPLEX, ALLOCATABLE :: G_bar(:,:), temp(:,:)
  COMPLEX, ALLOCATABLE :: R_mat(:,:), L_mat(:,:), s_vec(:)

  EXTERNAL :: CGEEVX, LSAME, CGEMM

  info = 0
  use_vl = LSAME(jobvl, 'V')
  use_vr = LSAME(jobvr, 'V')

  ALLOCATE(ac(n, n), vl_int(n, n), vr_int(n, n))
  ALLOCATE(G_bar(n, n), temp(n, n), R_mat(n, n), L_mat(n, n), s_vec(n))

  DO j = 1, n
    DO i = 1, n
      ac(i, j) = a(i, j)
    END DO
  END DO

  CALL CGEEVX(balanc, 'V', 'V', sense, n, ac, n, w, vl_int, n, vr_int, n, &
               ilo, ihi, scale, abnrm, rconde, rcondv, work, lwork, rwork, info)
  IF (info /= 0) THEN
    DEALLOCATE(ac, vl_int, vr_int, G_bar, temp, R_mat, L_mat, s_vec)
    RETURN
  END IF

  IF (use_vl) THEN
    DO j = 1, n
      DO i = 1, n
        vl(i, j) = vl_int(i, j)
      END DO
    END DO
  END IF
  IF (use_vr) THEN
    DO j = 1, n
      DO i = 1, n
        vr(i, j) = vr_int(i, j)
      END DO
    END DO
  END IF

  DO k = 1, n
    uv = CZERO
    DO i = 1, n
      uv = uv + CONJG(vl_int(i, k)) * vr_int(i, k)
    END DO
    s_vec(k) = uv
    IF (ABS(uv) < DEF_TOL) THEN
      info = -100
      DEALLOCATE(ac, vl_int, vr_int, G_bar, temp, R_mat, L_mat, s_vec)
      RETURN
    END IF
  END DO

  DO i = 1, n
    DO j = i+1, n
      IF (ABS(w(i) - w(j)) < EIG_TOL) THEN
        info = -101
        DEALLOCATE(ac, vl_int, vr_int, G_bar, temp, R_mat, L_mat, s_vec)
        RETURN
      END IF
    END DO
  END DO

  IF (use_vr) THEN
    CALL CGEMM('C', 'N', n, n, n, CONE, vr_int, n, vrd, ldvr, CZERO, R_mat, n)
  ELSE
    DO j = 1, n
      DO i = 1, n
        R_mat(i, j) = CZERO
      END DO
    END DO
  END IF

  IF (use_vl) THEN
    CALL CGEMM('C', 'N', n, n, n, CONE, vl_int, n, vld, ldvl, CZERO, L_mat, n)
  ELSE
    DO j = 1, n
      DO i = 1, n
        L_mat(i, j) = CZERO
      END DO
    END DO
  END IF

  DO i = 1, n
    G_bar(i, i) = wd(i) / CONJG(s_vec(i))
    DO j = 1, n
      IF (j /= i) THEN
        G_bar(j, i) = (R_mat(j, i) / CONJG(s_vec(j)) &
                     - CONJG(L_mat(i, j)) / CONJG(s_vec(i))) &
                     / CONJG(w(i) - w(j))
      END IF
    END DO
  END DO

  CALL CGEMM('N', 'N', n, n, n, CONE, vl_int, n, G_bar, n, CZERO, temp, n)
  CALL CGEMM('N', 'C', n, n, n, CONE, temp, n, vr_int, n, CZERO, ad, lda)

  DEALLOCATE(ac, vl_int, vr_int, G_bar, temp, R_mat, L_mat, s_vec)
END SUBROUTINE CGEEVX_B
