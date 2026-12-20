import json, struct, sys
for path in sys.argv[1:]:
    b = open(path, "rb").read()
    j = json.loads(b[20:20 + struct.unpack("<I", b[12:16])[0]])
    print("==", path, j.get("extensionsUsed"))
    for n in j["nodes"]:
        if "mesh" in n:
            prims = j["meshes"][n["mesh"]]["primitives"]
            acc = [j["accessors"][p["attributes"]["POSITION"]] for p in prims]
            lo = [round(min(a["min"][i] for a in acc), 3) for i in range(3)]
            hi = [round(max(a["max"][i] for a in acc), 3) for i in range(3)]
            print(n.get("name"), sum(a["count"] for a in acc), lo, hi, "xf" if any(k in n for k in ("translation", "scale", "rotation", "matrix")) else "")
