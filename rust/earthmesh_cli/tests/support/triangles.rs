pub fn vertex_touching_pair(triangles: &[[i32; 3]]) -> [usize; 2] {
    for (i, a) in triangles.iter().enumerate().skip(2) {
        for (j, b) in triangles.iter().enumerate().skip(i + 1) {
            if a.iter().filter(|v| b.contains(v)).count() == 1 {
                return [i, j];
            }
        }
    }
    panic!("the regional mesh must include two faces sharing exactly one vertex");
}
