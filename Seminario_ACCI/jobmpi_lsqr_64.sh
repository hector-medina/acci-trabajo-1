mpiexec -n 4  ./lsqr    -file /scratch/Seminario_ACCI/A64_30.petsc \
                        -fileb /scratch/Seminario_ACCI/b64_30_forbild.petsc \
                        -filex x_lsqr_64.m \
                        -ksp_max_it 2000 \
                        -ksp_rtol 1e-8 \
                        -ksp_monitor \
                        -ksp_view \
                        -ksp_converged_reason