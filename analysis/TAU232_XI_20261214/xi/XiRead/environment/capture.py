import platform,sys,json,numpy,pandas,matplotlib
print(json.dumps(dict(python=sys.version,os=platform.platform(),numpy=numpy.__version__,pandas=pandas.__version__,matplotlib=matplotlib.__version__),indent=2))
