fn main() {
    // cc prints other rerun conditions, which turn off cargo's default check
    println!("cargo:rerun-if-changed=c_src/qfc.c");
    cc::Build::new().file("c_src/qfc.c").compile("qfc");
}
